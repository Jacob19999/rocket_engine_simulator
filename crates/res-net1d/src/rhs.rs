//! Right-hand side `dy/dt = f(t, y)` of the network (spec 02 §1–§5).
//!
//! Spatial scheme per pipe (spec 02 §2): cell-centred finite volume, MUSCL /
//! van Albada reconstruction, AUSM⁺-up flux, `p_i ΔA` area source. The
//! pressure is reconstructed as its deviation from a local discrete
//! hydrostatic balance so that a fluid at rest in a body-force field is
//! exactly steady (ERRATA E-011); density, velocity and internal energy are
//! reconstructed as specified and give the face sound speed and enthalpy.
//!
//! Boundaries are ghost states at the face (spec 02 §4). Branch ends impose
//! the branch mass flow at the face with the face pressure from the
//! outgoing acoustic characteristic (ERRATA E-013).

use res_props::{Fluid, Phase, State};
use res_valve::restriction::{self, Law};

use crate::closure::{churchill, nusselt};
use crate::flux::{ausm_plus_up, van_albada_smooth, Face};
use crate::net::{End, Link, Network, NodeKind, NodePort, Side};
use crate::{NetError, Result};

/// Cut-off Mach number used in explicit (time-accurate) runs (ERRATA E-012).
pub const CUTOFF_MACH_EXPLICIT: f64 = 1.0;

/// Time-dependent inputs of one evaluation.
#[derive(Clone, Copy, Debug)]
pub struct Ctx<'a> {
    pub t: f64,
    /// Ambient pressure, Pa.
    pub p_amb: f64,
    /// Stroke of each branch, 0..1 (orifices: 1).
    pub x: &'a [f64],
    /// Explicit time-accurate evaluation (cut-off Mach, branch coupling).
    pub explicit: bool,
    /// Steady solve: tank contents are held fixed.
    pub freeze_tanks: bool,
    /// Explicit stage step (node compliance term of the branch update), s.
    pub dt: f64,
}

pub(crate) fn blank_state() -> State {
    State {
        rho: 0.0,
        e: 0.0,
        p: 0.0,
        t: 0.0,
        c: 0.0,
        x: 2.0,
        s: 0.0,
        h: 0.0,
        phase: Phase::Gas,
        dp_drho: 0.0,
        dp_de: 0.0,
        dt_drho: 0.0,
        dt_de: 0.0,
    }
}

/// Imposed face flux at a pipe end (branch or mass-flow boundary).
#[derive(Clone, Copy, Debug, Default)]
pub struct Imposed {
    /// Mass flow into the pipe, kg/s.
    pub mdot_in: f64,
    /// Total enthalpy carried, J/kg.
    pub h: f64,
    /// Face pressure, Pa.
    pub p: f64,
    /// Density for the face velocity, kg/m³.
    pub rho: f64,
}

pub struct PipeWork {
    pub st: Vec<State>,
    pub u: Vec<f64>,
    /// Face fluxes times face area `[kg/s, N, W]`, `n + 1`.
    pub flux: Vec<[f64; 3]>,
    /// Friction coefficient: `d(ρu)/dt|_friction = −β ρu`.
    pub beta: Vec<f64>,
    /// Wall heat `[q (W/m³), κ (1/s)]` with `∂q/∂(ρE) = −κ`.
    pub heat: Vec<[f64; 2]>,
    pub imposed: [Option<Imposed>; 2],
    pub ghost_guess: [(f64, f64); 2],
    /// Face pressure at each end (for output), Pa.
    pub p_end: [f64; 2],
    diffs: Vec<[f64; 4]>,
    slopes: Vec<[f64; 4]>,
}

#[derive(Clone)]
pub struct NodeWork {
    /// Pressure at plain and ullage ports, Pa.
    pub p: f64,
    /// Tank outlet pressure including the liquid head, Pa.
    pub p_out: f64,
    /// Junction / ullage / reservoir stagnation / outlet back-flow state.
    pub st: State,
    /// Tank outlet stagnation state.
    pub st_out: State,
    /// `∂p/∂m` at plain / ullage ports and at the tank outlet, Pa/kg.
    pub dp_dm: f64,
    pub dp_dm_out: f64,
    pub rho_l: f64,
    pub v_g: f64,
    /// Liquid level above the outlet, m.
    pub level: f64,
    /// Inflows accumulated during an evaluation (into junction / ullage / gas tank).
    pub m_in: f64,
    pub e_in: f64,
    /// Liquid mass inflow through a tank outlet.
    pub m_in_liq: f64,
    /// Outflow through each link, `(kg/s, W)`, same order as `Node::links`.
    pub port_flow: Vec<(f64, f64)>,
    guess: Option<(f64, f64)>,
    guess_out: Option<(f64, f64)>,
}

#[derive(Clone, Copy, Debug)]
pub struct BranchWork {
    pub cda: f64,
    pub closed: bool,
    /// `p_a0 − p_b0`, Pa.
    pub dp0: f64,
    /// Sum of side impedances, Pa/(kg/s).
    pub z: f64,
    /// Sum of side node compliance terms `∂p/∂m`, Pa/kg.
    pub dp_dm: f64,
    /// Quasi-steady resistance `Δp_loss = R ṁ|ṁ|`, Pa/(kg/s)².
    pub r: f64,
    /// Inertance `(L/A)_eff`, 1/m.
    pub la: f64,
    pub h_up: f64,
    pub t_up: f64,
    pub p_side: [f64; 2],
    pub law: Law,
}

pub struct Work {
    pub pipes: Vec<PipeWork>,
    pub nodes: Vec<NodeWork>,
    pub branches: Vec<BranchWork>,
    /// Mass and energy rates into the conservation domain (boundaries and
    /// sources) of the last evaluation.
    pub mass_in: f64,
    pub energy_in: f64,
    /// Faces that fell back to first order (spec 02 §2.1), cumulative.
    pub fallback_faces: u64,
    /// Restriction-law evaluations that returned no flow for a positive Δp
    /// and used the small-Δp resistance instead, cumulative.
    pub law_fallbacks: u64,
}

impl Work {
    pub fn new(net: &Network) -> Self {
        Self {
            pipes: net
                .pipes
                .iter()
                .map(|p| PipeWork {
                    st: vec![blank_state(); p.n],
                    u: vec![0.0; p.n],
                    flux: vec![[0.0; 3]; p.n + 1],
                    beta: vec![0.0; p.n],
                    heat: vec![[0.0; 2]; p.n],
                    imposed: [None, None],
                    ghost_guess: [(0.0, 0.0); 2],
                    p_end: [0.0; 2],
                    diffs: vec![[0.0; 4]; p.n + 1],
                    slopes: vec![[0.0; 4]; p.n],
                })
                .collect(),
            nodes: net
                .nodes
                .iter()
                .map(|n| NodeWork {
                    p: 0.0,
                    p_out: 0.0,
                    st: blank_state(),
                    st_out: blank_state(),
                    dp_dm: 0.0,
                    dp_dm_out: 0.0,
                    rho_l: 0.0,
                    v_g: 0.0,
                    level: 0.0,
                    m_in: 0.0,
                    e_in: 0.0,
                    m_in_liq: 0.0,
                    port_flow: vec![(0.0, 0.0); n.links.len()],
                    guess: None,
                    guess_out: None,
                })
                .collect(),
            branches: vec![
                BranchWork {
                    cda: 0.0,
                    closed: true,
                    dp0: 0.0,
                    z: 0.0,
                    dp_dm: 0.0,
                    r: 0.0,
                    la: 1.0,
                    h_up: 0.0,
                    t_up: 0.0,
                    p_side: [0.0; 2],
                    law: Law::Auto,
                };
                net.branches.len()
            ],
            mass_in: 0.0,
            energy_in: 0.0,
            fallback_faces: 0,
            law_fallbacks: 0,
        }
    }
}

/// What a branch side sees.
#[derive(Clone, Copy)]
struct SideInfo {
    /// Pressure at the port without the flow-dependent impedance term.
    p0: f64,
    /// Static port pressure (for the downstream pressure of the law).
    p_s: f64,
    /// Acoustic impedance `c/A` (pipe ends), Pa/(kg/s).
    z: f64,
    /// `∂p/∂m` of a node volume, Pa/kg.
    dp_dm: f64,
    /// State of fluid leaving this side into the branch.
    st: State,
    /// Total enthalpy of fluid leaving this side.
    h_tot: f64,
    closed: bool,
}

fn hydro(net: &Network, pipe: usize) -> f64 {
    net.accel * net.pipes[pipe].sin_theta
}

impl Network {
    /// Evaluate `dydt = f(t, y)`. Also fills `ws` with the quantities the
    /// integrators and the output need.
    pub fn rhs(&self, ctx: &Ctx, y: &[f64], dydt: &mut [f64], ws: &mut Work) -> Result<()> {
        dydt.fill(0.0);
        ws.mass_in = 0.0;
        ws.energy_in = 0.0;

        // 1. cell states
        for (k, p) in self.pipes.iter().enumerate() {
            let pw = &mut ws.pipes[k];
            for i in 0..p.n {
                let o = p.off + 3 * i;
                let rho = y[o];
                let u = y[o + 1] / rho;
                let e = y[o + 2] / rho - 0.5 * u * u;
                pw.st[i] = p
                    .fluid
                    .state(rho, e)
                    .map_err(|err| NetError::state(&format!("pipe '{}' cell {i}", p.id), err))?;
                pw.u[i] = u;
            }
            pw.imposed = [None, None];
        }

        // 2. node states
        for (j, n) in self.nodes.iter().enumerate() {
            let nw = &mut ws.nodes[j];
            nw.m_in = 0.0;
            nw.e_in = 0.0;
            nw.m_in_liq = 0.0;
            nw.port_flow.iter_mut().for_each(|f| *f = (0.0, 0.0));
            let what = |s: &str| format!("node '{}': {s}", n.id);
            match &n.kind {
                NodeKind::Junction { volume } => {
                    let (m, u) = (y[n.off], y[n.off + 1]);
                    let st = n
                        .fluid
                        .state(m / volume, u / m)
                        .map_err(|e| NetError::state(&what("junction state"), e))?;
                    nw.p = st.p;
                    nw.dp_dm = st.c * st.c / volume;
                    nw.st = st;
                }
                NodeKind::Tank(tk) => {
                    let (m_l, t_l, m_g, u_g) = (y[n.off], y[n.off + 1], y[n.off + 2], y[n.off + 3]);
                    match &tk.liquid {
                        Some(liq) if m_l > 0.0 => {
                            let mut p_u = if nw.p > 0.0 { nw.p } else { 1.0e5 };
                            let mut stg = blank_state();
                            let mut rho_l = 0.0;
                            for it in 0..20 {
                                let sl = liq
                                    .state_pt_near(p_u, t_l, nw.guess_out)
                                    .map_err(|e| NetError::state(&what("tank liquid"), e))?;
                                nw.guess_out = Some((sl.rho, sl.e));
                                rho_l = sl.rho;
                                let v_g = tk.volume - m_l / rho_l;
                                if !(v_g > 0.0) {
                                    return Err(NetError::Solver(what(
                                        "tank is overfilled (no ullage volume)",
                                    )));
                                }
                                stg = tk
                                    .gas
                                    .state(m_g / v_g, u_g / m_g)
                                    .map_err(|e| NetError::state(&what("tank ullage"), e))?;
                                nw.v_g = v_g;
                                let done = (stg.p - p_u).abs() <= 1e-13 * stg.p;
                                p_u = stg.p;
                                if done || it == 19 {
                                    break;
                                }
                            }
                            nw.rho_l = rho_l;
                            nw.level = m_l / rho_l / tk.area;
                            nw.p = p_u;
                            nw.p_out = p_u + rho_l * self.accel * nw.level;
                            nw.st_out = liq
                                .state_pt_near(nw.p_out, t_l, nw.guess_out)
                                .map_err(|e| NetError::state(&what("tank outlet"), e))?;
                            nw.dp_dm = stg.c * stg.c / nw.v_g;
                            nw.dp_dm_out = stg.rho * stg.c * stg.c / (nw.v_g * rho_l);
                            nw.st = stg;
                        }
                        Some(_) => {
                            return Err(NetError::Solver(what("tank has run empty")));
                        }
                        None => {
                            let stg = tk
                                .gas
                                .state(m_g / tk.volume, u_g / m_g)
                                .map_err(|e| NetError::state(&what("gas tank"), e))?;
                            nw.v_g = tk.volume;
                            nw.level = 0.0;
                            nw.p = stg.p;
                            nw.p_out = stg.p;
                            nw.dp_dm = stg.c * stg.c / tk.volume;
                            nw.dp_dm_out = nw.dp_dm;
                            nw.st = stg;
                            nw.st_out = stg;
                        }
                    }
                }
                NodeKind::Reservoir { p0, t0 } => {
                    nw.st = n
                        .fluid
                        .state_pt_near(*p0, *t0, nw.guess)
                        .map_err(|e| NetError::state(&what("reservoir"), e))?;
                    nw.guess = Some((nw.st.rho, nw.st.e));
                    nw.p = *p0;
                }
                NodeKind::Outlet { p, t_back } => {
                    nw.st = n
                        .fluid
                        .state_pt_near(*p, *t_back, nw.guess)
                        .map_err(|e| NetError::state(&what("outlet back-flow state"), e))?;
                    nw.guess = Some((nw.st.rho, nw.st.e));
                    nw.p = *p;
                }
                NodeKind::Ambient { t_back } => {
                    nw.st = n
                        .fluid
                        .state_pt_near(ctx.p_amb, *t_back, nw.guess)
                        .map_err(|e| NetError::state(&what("ambient back-flow state"), e))?;
                    nw.guess = Some((nw.st.rho, nw.st.e));
                    nw.p = ctx.p_amb;
                }
                NodeKind::Cap | NodeKind::MassFlow { .. } => {}
            }
        }

        // 3. branches
        for (b, br) in self.branches.iter().enumerate() {
            let sa = self.side_info(br.sides[0], ws);
            let sb = self.side_info(br.sides[1], ws);
            let mdot = y[br.off];
            let cda = br.cda(ctx.x[b]);
            let closed = !(cda > 0.0) || sa.closed || sb.closed;
            let mut bw = BranchWork {
                cda,
                closed,
                dp0: sa.p0 - sb.p0,
                z: sa.z + sb.z,
                dp_dm: sa.dp_dm + sb.dp_dm,
                r: f64::INFINITY,
                la: br.inertance,
                h_up: 0.0,
                t_up: 0.0,
                p_side: [sa.p0, sb.p0],
                law: br.opts.law,
            };
            if closed {
                dydt[br.off] = 0.0;
            } else {
                let (up, dn) = if bw.dp0 >= 0.0 {
                    (&sa, &sb)
                } else {
                    (&sb, &sa)
                };
                let dp_law = up.st.p - dn.p_s;
                let r0 = 1.0 / (2.0 * up.st.rho * cda * cda);
                bw.r = if dp_law <= 1e-6 * up.st.p {
                    r0
                } else {
                    let (m, law) = restriction::mass_flow(&br.fluid, &up.st, dn.p_s, cda, &br.opts)
                        .map_err(|e| NetError::Solver(format!("branch '{}': {e}", br.id)))?;
                    bw.law = law;
                    if m > 0.0 {
                        dp_law / (m * m)
                    } else {
                        ws.law_fallbacks += 1;
                        r0
                    }
                };
                dydt[br.off] = (bw.dp0 - bw.z * mdot - bw.r * mdot * mdot.abs()) / bw.la;
                let (h_up, t_up) = if mdot >= 0.0 {
                    (sa.h_tot, sa.st.t)
                } else {
                    (sb.h_tot, sb.st.t)
                };
                bw.h_up = h_up;
                bw.t_up = t_up;
                bw.p_side = [sa.p0 - sa.z * mdot, sb.p0 + sb.z * mdot];
            }
            let m = if closed { 0.0 } else { mdot };
            for (s, sign) in [(Side::A, -1.0), (Side::B, 1.0)] {
                let inflow = sign * m; // into the attached object
                match br.sides[s as usize] {
                    Link::PipeEnd { pipe, end } => {
                        let k = self.pipes[pipe].end_cell(end);
                        ws.pipes[pipe].imposed[end as usize] = Some(Imposed {
                            mdot_in: inflow,
                            h: bw.h_up,
                            p: bw.p_side[s as usize],
                            rho: ws.pipes[pipe].st[k].rho,
                        });
                    }
                    Link::Node { node, port } => {
                        let li = self.nodes[node]
                            .links
                            .iter()
                            .position(|l| l.1 == Link::Branch { branch: b, side: s })
                            .expect("branch link registered at its node");
                        node_inflow(self, ws, node, port, li, inflow, inflow * bw.h_up);
                    }
                    _ => unreachable!("branch sides connect to pipe ends or nodes"),
                }
            }
            ws.branches[b] = bw;
        }

        // 4. pipe fluxes
        for k in 0..self.pipes.len() {
            self.pipe_fluxes(ctx, k, ws)?;
        }

        // 5. cell residuals
        for (k, p) in self.pipes.iter().enumerate() {
            let g = hydro(self, k);
            let pw = &mut ws.pipes[k];
            for i in 0..p.n {
                let st = &pw.st[i];
                let (rho, u) = (st.rho, pw.u[i]);
                let (fm, fp) = (pw.flux[i], pw.flux[i + 1]);
                let v = p.vol[i];
                let mut r = [fm[0] - fp[0], fm[1] - fp[1], fm[2] - fp[2]];
                r[1] += st.p * (p.area[i + 1] - p.area[i]);
                // body force
                r[1] -= g * rho * v;
                let gw = -g * rho * u * v;
                r[2] += gw;
                ws.energy_in += gw;
                // friction and minor losses
                let d = p.diam[i];
                let need_tr = p.friction || p.wall_temperature.is_some();
                let (mut f_darcy, mut re, mut tr) = (0.0, 0.0, None);
                if need_tr {
                    let t = p
                        .fluid
                        .transport(st)
                        .map_err(|e| NetError::state(&format!("pipe '{}' cell {i}", p.id), e))?;
                    re = rho * u.abs() * d / t.mu;
                    f_darcy = churchill(re, p.roughness / d);
                    tr = Some(t);
                }
                let beta = ((if p.friction { f_darcy } else { 0.0 }) / (2.0 * d)
                    + 0.5 * p.kprime[i])
                    * u.abs();
                pw.beta[i] = beta;
                r[1] -= beta * rho * u * v;
                // wall heat transfer
                pw.heat[i] = [0.0, 0.0];
                if let (Some(tw), Some(t)) = (p.wall_temperature, tr) {
                    let pr = t.cp * t.mu / t.k;
                    let h = nusselt(re, pr, churchill(re, p.roughness / d)) * t.k / d;
                    let perim_len = std::f64::consts::PI * d * p.dx;
                    let q = h * (tw - st.t) * perim_len;
                    r[2] += q;
                    ws.energy_in += q;
                    pw.heat[i] = [q / v, h * perim_len * st.dt_de / (rho * v)];
                }
                let o = p.off + 3 * i;
                dydt[o] = r[0] / v;
                dydt[o + 1] = r[1] / v;
                dydt[o + 2] = r[2] / v;
            }
        }

        // 6. node derivatives
        for (j, n) in self.nodes.iter().enumerate() {
            let nw = &ws.nodes[j];
            match &n.kind {
                NodeKind::Junction { .. } => {
                    dydt[n.off] = nw.m_in;
                    dydt[n.off + 1] = nw.e_in;
                }
                NodeKind::Tank(tk) => {
                    if ctx.freeze_tanks {
                        continue;
                    }
                    if tk.liquid.is_some() {
                        let dv_g = -nw.m_in_liq / nw.rho_l;
                        dydt[n.off] = nw.m_in_liq;
                        dydt[n.off + 1] = 0.0; // interface heat and mass transfer off (spec 02 §5)
                        dydt[n.off + 2] = nw.m_in;
                        let work = -nw.p * dv_g;
                        dydt[n.off + 3] = nw.e_in + work;
                        ws.energy_in += work;
                    } else {
                        dydt[n.off + 2] = nw.m_in;
                        dydt[n.off + 3] = nw.e_in;
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    fn side_info(&self, link: Link, ws: &Work) -> SideInfo {
        match link {
            Link::PipeEnd { pipe, end } => {
                let p = &self.pipes[pipe];
                let k = p.end_cell(end);
                let pw = &ws.pipes[pipe];
                let st = pw.st[k];
                let u = pw.u[k];
                let g = hydro(self, pipe);
                let (p_s, u_out) = match end {
                    End::A => (st.p + 0.5 * g * st.rho * p.dx, -u),
                    End::B => (st.p - 0.5 * g * st.rho * p.dx, u),
                };
                SideInfo {
                    p0: p_s + st.rho * st.c * u_out,
                    p_s,
                    z: st.c / p.end_area(end),
                    dp_dm: 0.0,
                    st,
                    h_tot: st.h + 0.5 * u * u,
                    closed: false,
                }
            }
            Link::Node { node, port } => {
                let n = &self.nodes[node];
                let nw = &ws.nodes[node];
                let (p0, st, dp_dm) = match (&n.kind, port) {
                    (NodeKind::Cap, _) => {
                        return SideInfo {
                            p0: 0.0,
                            p_s: 0.0,
                            z: 0.0,
                            dp_dm: 0.0,
                            st: blank_state(),
                            h_tot: 0.0,
                            closed: true,
                        }
                    }
                    (NodeKind::Tank(_), NodePort::TankOut) => (nw.p_out, nw.st_out, nw.dp_dm_out),
                    (NodeKind::Junction { .. } | NodeKind::Tank(_), _) => (nw.p, nw.st, nw.dp_dm),
                    _ => (nw.p, nw.st, 0.0),
                };
                SideInfo {
                    p0,
                    p_s: p0,
                    z: 0.0,
                    dp_dm,
                    st,
                    h_tot: st.h,
                    closed: false,
                }
            }
            _ => unreachable!(),
        }
    }

    fn pipe_fluxes(&self, ctx: &Ctx, k: usize, ws: &mut Work) -> Result<()> {
        let p = &self.pipes[k];
        let n = p.n;
        let g = hydro(self, k);
        let hdx = 0.5 * g * p.dx;
        let cutoff = if ctx.explicit {
            CUTOFF_MACH_EXPLICIT
        } else {
            p.cutoff_mach
        };

        // boundary conditions: ghost face states or imposed fluxes
        let mut ghosts: [Option<(Face, f64)>; 2] = [None, None]; // (ghost face state, ghost e)
        for end in [End::A, End::B] {
            let e_idx = end as usize;
            let i = p.end_cell(end);
            let (st, u) = (ws.pipes[k].st[i], ws.pipes[k].u[i]);
            let p_face = match end {
                End::A => st.p + hdx * st.rho,
                End::B => st.p - hdx * st.rho,
            };
            // velocity into the pipe
            let u_in = match end {
                End::A => u,
                End::B => -u,
            };
            match p.ends[e_idx] {
                Link::Branch { .. } => {} // imposed in step 3
                Link::Node { node, port } => {
                    let nd = &self.nodes[node];
                    let nw = &ws.nodes[node];
                    match &nd.kind {
                        NodeKind::Junction { .. } => {
                            let s = nw.st;
                            ghosts[e_idx] = Some((
                                Face {
                                    rho: s.rho,
                                    u: 0.0,
                                    p: s.p,
                                    c: s.c,
                                    h: s.h,
                                },
                                s.e,
                            ));
                        }
                        NodeKind::Cap => {
                            ghosts[e_idx] = Some((
                                Face {
                                    rho: st.rho,
                                    u: -u,
                                    p: p_face,
                                    c: st.c,
                                    h: st.e + p_face / st.rho + 0.5 * u * u,
                                },
                                st.e,
                            ));
                        }
                        NodeKind::MassFlow { mdot, t } => {
                            // characteristic face pressure with the prescribed inflow
                            let mut pf = p_face;
                            let mut sin = st;
                            let area = p.end_area(end);
                            for _ in 0..3 {
                                sin = p
                                    .fluid
                                    .state_pt_near(pf, *t, Some((sin.rho, sin.e)))
                                    .map_err(|e| {
                                        NetError::state(
                                            &format!("mass-flow boundary '{}'", nd.id),
                                            e,
                                        )
                                    })?;
                                let u_face_in = mdot / (sin.rho * area);
                                pf = p_face + st.rho * st.c * (u_face_in - u_in);
                            }
                            let u_face_in = mdot / (sin.rho * area);
                            ws.pipes[k].imposed[e_idx] = Some(Imposed {
                                mdot_in: *mdot,
                                h: sin.h + 0.5 * u_face_in * u_face_in,
                                p: pf,
                                rho: sin.rho,
                            });
                        }
                        _ => {
                            // stagnation-type: tank, reservoir, outlet, ambient (ERRATA E-022)
                            let (stag, p_n) = match (&nd.kind, port) {
                                (NodeKind::Tank(_), NodePort::TankOut) => (nw.st_out, nw.p_out),
                                _ => (nw.st, nw.p),
                            };
                            let face = if u_in >= 0.0 {
                                let guess = match ws.pipes[k].ghost_guess[e_idx] {
                                    (r, e) if r > 0.0 => (r, e),
                                    _ => (stag.rho, stag.e),
                                };
                                let s = p
                                    .fluid
                                    .static_from_total(stag.h, stag.s, u, guess)
                                    .map_err(|e| {
                                        NetError::state(
                                            &format!("pipe '{}' inlet from '{}'", p.id, nd.id),
                                            e,
                                        )
                                    })?;
                                ws.pipes[k].ghost_guess[e_idx] = (s.rho, s.e);
                                (
                                    Face {
                                        rho: s.rho,
                                        u,
                                        p: s.p,
                                        c: s.c,
                                        h: stag.h,
                                    },
                                    s.e,
                                )
                            } else if -u_in >= st.c {
                                (
                                    Face {
                                        rho: st.rho,
                                        u,
                                        p: p_face,
                                        c: st.c,
                                        h: st.e + p_face / st.rho + 0.5 * u * u,
                                    },
                                    st.e,
                                )
                            } else {
                                let rho_g = st.rho + (p_n - p_face) / (st.c * st.c);
                                if !(rho_g > 0.0) {
                                    return Err(NetError::Solver(format!(
                                        "pipe '{}': outflow ghost density is not positive",
                                        p.id
                                    )));
                                }
                                let e_g = st.e + st.p / (st.rho * st.rho) * (rho_g - st.rho);
                                (
                                    Face {
                                        rho: rho_g,
                                        u,
                                        p: p_n,
                                        c: st.c,
                                        h: e_g + p_n / rho_g + 0.5 * u * u,
                                    },
                                    e_g,
                                )
                            };
                            ghosts[e_idx] = Some(face);
                        }
                    }
                }
                _ => unreachable!(),
            }
        }

        let pw = &mut ws.pipes[k];
        // hydrostatically corrected differences at faces 0..=n: [ρ, u, e, p]
        for j in 1..n {
            let (a, b) = (&pw.st[j - 1], &pw.st[j]);
            pw.diffs[j] = [
                b.rho - a.rho,
                pw.u[j] - pw.u[j - 1],
                b.e - a.e,
                b.p - a.p + hdx * (a.rho + b.rho),
            ];
        }
        pw.diffs[0] = match ghosts[0] {
            Some((gf, ge)) => {
                let c = &pw.st[0];
                [
                    c.rho - gf.rho,
                    pw.u[0] - gf.u,
                    c.e - ge,
                    c.p + hdx * c.rho - gf.p,
                ]
            }
            None => [0.0; 4],
        };
        pw.diffs[n] = match ghosts[1] {
            Some((gf, ge)) => {
                let c = &pw.st[n - 1];
                [
                    gf.rho - c.rho,
                    gf.u - pw.u[n - 1],
                    ge - c.e,
                    gf.p - (c.p - hdx * c.rho),
                ]
            }
            None => [0.0; 4],
        };
        let kappa = p.limiter_epsilon;
        for i in 0..n {
            let (dm, dp) = (pw.diffs[i], pw.diffs[i + 1]);
            let s = &pw.st[i];
            let c2 = s.c * s.c;
            let eps = [kappa * s.rho, kappa * s.c, kappa * c2, kappa * s.rho * c2];
            pw.slopes[i] =
                std::array::from_fn(|q| van_albada_smooth(dm[q], dp[q], eps[q] * eps[q]));
        }

        // face states
        let fluid = &p.fluid;
        let first = |pw: &PipeWork, i: usize, plus: bool| -> Face {
            let s = &pw.st[i];
            let pf = if plus {
                s.p - hdx * s.rho
            } else {
                s.p + hdx * s.rho
            };
            let u = pw.u[i];
            Face {
                rho: s.rho,
                u,
                p: pf,
                c: s.c,
                h: s.e + pf / s.rho + 0.5 * u * u,
            }
        };
        let recon = |pw: &PipeWork, i: usize, plus: bool| -> Option<Face> {
            let s = &pw.st[i];
            let sl = pw.slopes[i];
            let sg = if plus { 0.5 } else { -0.5 };
            let rho = s.rho + sg * sl[0];
            let u = pw.u[i] + sg * sl[1];
            let e = s.e + sg * sl[2];
            let pf = if plus {
                s.p - hdx * s.rho
            } else {
                s.p + hdx * s.rho
            } + sg * sl[3];
            let c = if sl[0] == 0.0 && sl[2] == 0.0 {
                s.c
            } else {
                let fs = state_checked(fluid, rho, e)?;
                if (fs.phase == Phase::TwoPhase) != (s.phase == Phase::TwoPhase) {
                    return None;
                }
                fs.c
            };
            if !(rho > 0.0) {
                return None;
            }
            Some(Face {
                rho,
                u,
                p: pf,
                c,
                h: e + pf / rho + 0.5 * u * u,
            })
        };

        let mut fallbacks = 0;
        for j in 1..n {
            let (l, r) = match (recon(pw, j - 1, true), recon(pw, j, false)) {
                (Some(l), Some(r)) => (l, r),
                _ => {
                    fallbacks += 1;
                    (first(pw, j - 1, true), first(pw, j, false))
                }
            };
            let f = ausm_plus_up(&l, &r, cutoff);
            let a = p.area[j];
            pw.flux[j] = [f[0] * a, f[1] * a, f[2] * a];
        }
        for end in [End::A, End::B] {
            let (j, i) = match end {
                End::A => (0, 0),
                End::B => (n, n - 1),
            };
            let a = p.area[j];
            let plus = end == End::B;
            if let Some((gf, _)) = ghosts[end as usize] {
                let inner = match recon(pw, i, plus) {
                    Some(f) => f,
                    None => {
                        fallbacks += 1;
                        first(pw, i, plus)
                    }
                };
                // a wall sees the mirror image of the reconstructed face state,
                // which makes its mass and energy flux exactly zero (ERRATA E-024)
                let wall = matches!(
                    p.ends[end as usize],
                    Link::Node { node, .. } if matches!(self.nodes[node].kind, NodeKind::Cap)
                );
                let gf = if wall {
                    Face {
                        u: -inner.u,
                        ..inner
                    }
                } else {
                    gf
                };
                let (l, r) = if plus { (inner, gf) } else { (gf, inner) };
                let mut f = ausm_plus_up(&l, &r, cutoff);
                if wall {
                    f[0] = 0.0;
                    f[2] = 0.0;
                }
                pw.flux[j] = [f[0] * a, f[1] * a, f[2] * a];
                pw.p_end[end as usize] = if wall { f[1] } else { 0.5 * (l.p + r.p) };
            } else if let Some(im) = pw.imposed[end as usize] {
                // flux in +x
                let fm = if plus { -im.mdot_in } else { im.mdot_in };
                let u_face = fm / (im.rho * a);
                pw.flux[j] = [fm, fm * u_face + im.p * a, fm * im.h];
                pw.p_end[end as usize] = im.p;
            }
        }
        ws.fallback_faces += fallbacks;

        // ghost-face exchange with nodes
        for end in [End::A, End::B] {
            if let Link::Node { node, port } = p.ends[end as usize] {
                let j = if end == End::A { 0 } else { n };
                let f = ws.pipes[k].flux[j];
                // flow into the node
                let (dm, de) = if end == End::A {
                    (-f[0], -f[2])
                } else {
                    (f[0], f[2])
                };
                let li = self.nodes[node]
                    .links
                    .iter()
                    .position(|l| l.1 == Link::PipeEnd { pipe: k, end })
                    .expect("pipe link registered at its node");
                node_inflow(self, ws, node, port, li, dm, de);
            }
        }
        Ok(())
    }
}

#[inline]
fn state_checked(fluid: &Fluid, rho: f64, e: f64) -> Option<State> {
    if !(rho > 0.0) {
        return None;
    }
    fluid.state(rho, e).ok()
}

/// Account a flow `(dm, de)` into node `node` through port role `port`.
fn node_inflow(
    net: &Network,
    ws: &mut Work,
    node: usize,
    port: NodePort,
    link: usize,
    dm: f64,
    de: f64,
) {
    let n = &net.nodes[node];
    let nw = &mut ws.nodes[node];
    nw.port_flow[link] = (-dm, -de);
    match &n.kind {
        NodeKind::Junction { .. } => {
            nw.m_in += dm;
            nw.e_in += de;
        }
        NodeKind::Tank(tk) => match port {
            NodePort::TankOut if tk.liquid.is_some() => {
                nw.m_in_liq += dm;
                // the liquid's energy is not a state: this flow leaves the energy domain (ERRATA E-023)
                ws.energy_in -= de;
            }
            _ => {
                nw.m_in += dm;
                nw.e_in += de;
            }
        },
        NodeKind::Cap => {}
        _ => {
            ws.mass_in -= dm;
            ws.energy_in -= de;
        }
    }
}
