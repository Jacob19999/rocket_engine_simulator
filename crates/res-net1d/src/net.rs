//! The L1 network: pipes, nodes and branches, and the global state layout
//! (spec 02 §1–§5).
//!
//! State vector `y`, in this order:
//! * pipe cells: `(ρ, ρu, ρE)` per cell (volume averages);
//! * junctions: `(m, U)`;
//! * tanks: `(m_l, T_l, m_g, U_g)`;
//! * branches: `ṁ` (inertance form, spec 02 §4).
//!
//! Valve actuators are advanced separately (ERRATA E-018) and enter the flow
//! equations through the branch stroke.

use res_props::{Fluid, State};
use res_valve::{Characteristic, RestrictionOpts};

use crate::flux::{CUTOFF_MACH_DEFAULT, LIMITER_EPSILON_DEFAULT};
use crate::{NetError, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum End {
    /// `x = 0`
    A = 0,
    /// `x = L`
    B = 1,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Side {
    A = 0,
    B = 1,
}

/// Role of a node port.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum NodePort {
    /// Junction port, boundary port.
    Plain,
    /// Tank outlet: liquid (or ullage gas for a gas-only tank).
    TankOut,
    /// Tank pressurant inlet or vent: ullage gas.
    TankUllage,
}

/// What a pipe end or a branch side is connected to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Link {
    Unset,
    PipeEnd { pipe: usize, end: End },
    Node { node: usize, port: NodePort },
    Branch { branch: usize, side: Side },
}

/// Pipe geometry and options.
#[derive(Clone, Debug)]
pub struct PipeSpec {
    pub length: f64,
    /// Inner diameter at end a.
    pub d_a: f64,
    /// Inner diameter at end b (linear taper; = `d_a` for a straight pipe).
    pub d_b: f64,
    /// Absolute wall roughness, m.
    pub roughness: f64,
    pub n_cells: usize,
    /// Angle above horizontal in the a→b direction, rad.
    pub inclination: f64,
    /// AUSM⁺-up cut-off Mach number `M_∞` for implicit runs (spec 02 §2.2).
    pub cutoff_mach: f64,
    /// Wall temperature for convective heat transfer; `None`: adiabatic.
    pub wall_temperature: Option<f64>,
    /// Concentrated minor losses `(x, K)`, spread over the cell containing `x`.
    pub minor_losses: Vec<(f64, f64)>,
    /// Wall friction on (spec 02 §1).
    pub friction: bool,
    /// Relative smoothing scale of the limiter (ERRATA E-021).
    pub limiter_epsilon: f64,
}

impl PipeSpec {
    pub fn straight(length: f64, diameter: f64, n_cells: usize) -> Self {
        Self {
            length,
            d_a: diameter,
            d_b: diameter,
            roughness: 0.0,
            n_cells,
            inclination: 0.0,
            cutoff_mach: CUTOFF_MACH_DEFAULT,
            wall_temperature: None,
            minor_losses: Vec::new(),
            friction: true,
            limiter_epsilon: LIMITER_EPSILON_DEFAULT,
        }
    }
}

pub struct Pipe {
    pub id: String,
    pub fluid: Fluid,
    pub n: usize,
    pub dx: f64,
    pub length: f64,
    /// Face areas, `n + 1`.
    pub area: Vec<f64>,
    /// Cell volumes `Δx (A_{i−½} + A_{i+½})/2`, `n`.
    pub vol: Vec<f64>,
    /// Cell-centre diameters (hydraulic diameters), `n`.
    pub diam: Vec<f64>,
    /// Distributed minor-loss coefficient per unit length `K'`, `n`.
    pub kprime: Vec<f64>,
    pub roughness: f64,
    pub sin_theta: f64,
    pub cutoff_mach: f64,
    pub wall_temperature: Option<f64>,
    pub friction: bool,
    pub limiter_epsilon: f64,
    pub ends: [Link; 2],
    pub off: usize,
}

impl Pipe {
    pub fn new(id: &str, fluid: Fluid, spec: &PipeSpec) -> Result<Self> {
        let bad = |m: &str| NetError::Build(format!("pipe '{id}': {m}"));
        if !(spec.length > 0.0 && spec.d_a > 0.0 && spec.d_b > 0.0) {
            return Err(bad("length and diameters must be positive"));
        }
        if spec.n_cells < 2 {
            return Err(bad("at least 2 cells"));
        }
        let n = spec.n_cells;
        let dx = spec.length / n as f64;
        let d_at = |x: f64| spec.d_a + (spec.d_b - spec.d_a) * x / spec.length;
        let area: Vec<f64> = (0..=n)
            .map(|i| {
                let d = d_at(i as f64 * dx);
                std::f64::consts::FRAC_PI_4 * d * d
            })
            .collect();
        let vol = (0..n).map(|i| 0.5 * dx * (area[i] + area[i + 1])).collect();
        let diam = (0..n).map(|i| d_at((i as f64 + 0.5) * dx)).collect();
        let mut kprime = vec![0.0; n];
        for &(x, k) in &spec.minor_losses {
            if !(0.0..=spec.length).contains(&x) {
                return Err(bad("minor loss position outside the pipe"));
            }
            let i = ((x / dx) as usize).min(n - 1);
            kprime[i] += k / dx;
        }
        Ok(Self {
            id: id.to_string(),
            fluid,
            n,
            dx,
            length: spec.length,
            area,
            vol,
            diam,
            kprime,
            roughness: spec.roughness,
            sin_theta: spec.inclination.sin(),
            cutoff_mach: spec.cutoff_mach,
            wall_temperature: spec.wall_temperature,
            friction: spec.friction,
            limiter_epsilon: spec.limiter_epsilon,
            ends: [Link::Unset, Link::Unset],
            off: 0,
        })
    }

    pub fn x_centres(&self) -> Vec<f64> {
        (0..self.n).map(|i| (i as f64 + 0.5) * self.dx).collect()
    }

    pub fn end_cell(&self, end: End) -> usize {
        match end {
            End::A => 0,
            End::B => self.n - 1,
        }
    }

    pub fn end_area(&self, end: End) -> f64 {
        match end {
            End::A => self.area[0],
            End::B => self.area[self.n],
        }
    }
}

/// Tank (spec 02 §5).
#[derive(Clone)]
pub struct Tank {
    pub volume: f64,
    /// Cross-section for the liquid head.
    pub area: f64,
    /// Stored liquid; `None` for a gas-only tank (pressure bottle), whose
    /// outlet delivers ullage gas.
    pub liquid: Option<Fluid>,
    pub gas: Fluid,
    pub m_l0: f64,
    pub t_l0: f64,
    pub m_g0: f64,
    pub u_g0: f64,
    /// Initial outlet-fluid density and sound speed (reference magnitudes).
    pub rho_ref: f64,
    pub c_ref: f64,
}

impl Tank {
    /// Tank with liquid fill fraction `fill` at `t_l`, ullage at `(p_u, t_g)`.
    pub fn new(
        volume: f64,
        area: f64,
        liquid: Option<Fluid>,
        gas: Fluid,
        fill: f64,
        t_l: f64,
        p_u: f64,
        t_g: f64,
    ) -> Result<Self> {
        if !(volume > 0.0 && area > 0.0 && (0.0..1.0).contains(&fill)) {
            return Err(NetError::Build(
                "tank: volume and area must be positive, 0 ≤ fill < 1".into(),
            ));
        }
        let (m_l0, liq_ref) = match &liquid {
            Some(l) if fill > 0.0 => {
                let st = l
                    .state_pt(p_u, t_l)
                    .map_err(|e| NetError::state("tank liquid", e))?;
                (st.rho * fill * volume, Some((st.rho, st.c)))
            }
            _ => (0.0, None),
        };
        let g = gas
            .state_pt(p_u, t_g)
            .map_err(|e| NetError::state("tank ullage", e))?;
        let v_g = volume * (1.0 - fill);
        Ok(Self {
            volume,
            area,
            liquid: if fill > 0.0 { liquid } else { None },
            gas,
            m_l0,
            t_l0: t_l,
            m_g0: g.rho * v_g,
            u_g0: g.rho * v_g * g.e,
            rho_ref: liq_ref.map_or(g.rho, |r| r.0),
            c_ref: liq_ref.map_or(g.c, |r| r.1),
        })
    }
}

pub enum NodeKind {
    /// 0D manifold volume (spec 02 §4).
    Junction {
        volume: f64,
    },
    Tank(Tank),
    /// Infinite reservoir: stagnation inlet `(p0, T0)`, static-pressure
    /// outlet `p0` for outflow.
    Reservoir {
        p0: f64,
        t0: f64,
    },
    /// Static-pressure outlet `p`; backflow enters at `(p, t_back)`.
    Outlet {
        p: f64,
        t_back: f64,
    },
    /// Ambient pressure from the environment; backflow at `t_back`.
    Ambient {
        t_back: f64,
    },
    /// Closed end (wall).
    Cap,
    /// Prescribed mass inflow into the attached pipe end at temperature `t`.
    MassFlow {
        mdot: f64,
        t: f64,
    },
}

pub struct Node {
    pub id: String,
    pub fluid: Fluid,
    pub kind: NodeKind,
    pub links: Vec<(NodePort, Link)>,
    pub off: usize,
    /// Initial `(p, T)` of a junction.
    pub init: Option<(f64, f64)>,
}

impl Node {
    pub fn n_states(&self) -> usize {
        match self.kind {
            NodeKind::Junction { .. } => 2,
            NodeKind::Tank(_) => 4,
            _ => 0,
        }
    }

    /// Whether the node is outside the conservation domain (a boundary).
    pub fn is_external(&self) -> bool {
        matches!(
            self.kind,
            NodeKind::Reservoir { .. }
                | NodeKind::Outlet { .. }
                | NodeKind::Ambient { .. }
                | NodeKind::MassFlow { .. }
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BranchKind {
    Orifice,
    Injector,
    Valve,
    CheckValve,
    ReliefValve,
}

pub struct Branch {
    pub id: String,
    pub kind: BranchKind,
    pub fluid: Fluid,
    pub cda_max: f64,
    pub cda_leak: f64,
    pub characteristic: Characteristic,
    pub opts: RestrictionOpts,
    /// `(L/A)_eff`, 1/m.
    pub inertance: f64,
    pub sides: [Link; 2],
    pub off: usize,
    /// Index into the actuator list.
    pub actuator: Option<usize>,
}

impl Branch {
    /// Effective area at stroke `x`: `max(CdA_max χ(x), CdA_leak)`.
    pub fn cda(&self, x: f64) -> f64 {
        (self.cda_max * self.characteristic.chi(x)).max(self.cda_leak)
    }

    /// Default inertance from geometry: `L_eff/A` with `L_eff = 2 d` and
    /// `A = C_d A_max / 0.7` the port area (ERRATA E-015).
    pub fn default_inertance(cda_max: f64) -> f64 {
        let a = cda_max / 0.7;
        let d = (4.0 * a / std::f64::consts::PI).sqrt();
        2.0 * d / a
    }
}

/// The assembled network.
pub struct Network {
    pub pipes: Vec<Pipe>,
    pub nodes: Vec<Node>,
    pub branches: Vec<Branch>,
    /// Body acceleration magnitude `a_b` (vehicle acceleration + gravity), m/s².
    pub accel: f64,
    pub n_state: usize,
    /// Initial `(p, T, u)` per pipe (uniform).
    pub pipe_init: Vec<Option<(f64, f64, f64)>>,
}

impl Network {
    pub fn new(accel: f64) -> Self {
        Self {
            pipes: Vec::new(),
            nodes: Vec::new(),
            branches: Vec::new(),
            accel,
            n_state: 0,
            pipe_init: Vec::new(),
        }
    }

    pub fn add_pipe(&mut self, pipe: Pipe, init: Option<(f64, f64, f64)>) -> usize {
        self.pipes.push(pipe);
        self.pipe_init.push(init);
        self.pipes.len() - 1
    }

    pub fn add_node(&mut self, id: &str, fluid: Fluid, kind: NodeKind) -> usize {
        self.nodes.push(Node {
            id: id.to_string(),
            fluid,
            kind,
            links: Vec::new(),
            off: 0,
            init: None,
        });
        self.nodes.len() - 1
    }

    pub fn add_branch(&mut self, b: Branch) -> usize {
        self.branches.push(b);
        self.branches.len() - 1
    }

    /// Connect a pipe end to a node port.
    pub fn connect_pipe_node(&mut self, pipe: usize, end: End, node: usize, port: NodePort) {
        self.pipes[pipe].ends[end as usize] = Link::Node { node, port };
        self.nodes[node]
            .links
            .push((port, Link::PipeEnd { pipe, end }));
    }

    /// Connect a branch side to a pipe end.
    pub fn connect_branch_pipe(&mut self, branch: usize, side: Side, pipe: usize, end: End) {
        self.branches[branch].sides[side as usize] = Link::PipeEnd { pipe, end };
        self.pipes[pipe].ends[end as usize] = Link::Branch { branch, side };
    }

    /// Connect a branch side to a node port.
    pub fn connect_branch_node(&mut self, branch: usize, side: Side, node: usize, port: NodePort) {
        self.branches[branch].sides[side as usize] = Link::Node { node, port };
        self.nodes[node]
            .links
            .push((port, Link::Branch { branch, side }));
    }

    /// Assign state offsets and check that everything is connected.
    pub fn finalize(&mut self) -> Result<()> {
        let mut off = 0;
        for p in &mut self.pipes {
            if p.ends.contains(&Link::Unset) {
                return Err(NetError::Build(format!(
                    "pipe '{}' has an unconnected end",
                    p.id
                )));
            }
            p.off = off;
            off += 3 * p.n;
        }
        for n in &mut self.nodes {
            n.off = off;
            off += n.n_states();
            if let NodeKind::MassFlow { .. } = n.kind {
                if n.links.len() != 1 || !matches!(n.links[0].1, Link::PipeEnd { .. }) {
                    return Err(NetError::Build(format!(
                        "mass-flow boundary '{}' must connect to exactly one pipe end",
                        n.id
                    )));
                }
            }
        }
        for b in &mut self.branches {
            if b.sides.contains(&Link::Unset) {
                return Err(NetError::Build(format!(
                    "branch '{}' has an unconnected side",
                    b.id
                )));
            }
            for s in b.sides {
                if let Link::Node { node, .. } = s {
                    if let NodeKind::MassFlow { .. } = self.nodes[node].kind {
                        return Err(NetError::Build(format!(
                            "branch '{}': a mass-flow boundary must connect to a pipe end",
                            b.id
                        )));
                    }
                }
            }
            b.off = off;
            off += 1;
        }
        self.n_state = off;
        Ok(())
    }

    /// Initial state from the stored pipe/junction/tank initial conditions.
    pub fn initial_state(&self) -> Result<Vec<f64>> {
        let mut y = vec![0.0; self.n_state];
        for (k, p) in self.pipes.iter().enumerate() {
            let (pr, t, u) = self.pipe_init[k].ok_or_else(|| {
                NetError::Build(format!("pipe '{}' has no initial condition", p.id))
            })?;
            let st = p
                .fluid
                .state_pt(pr, t)
                .map_err(|e| NetError::state(&format!("pipe '{}' initial state", p.id), e))?;
            for i in 0..p.n {
                self.set_cell(&mut y, k, i, &st, u);
            }
        }
        for n in &self.nodes {
            match &n.kind {
                NodeKind::Junction { volume } => {
                    let (pr, t) = n.init.ok_or_else(|| {
                        NetError::Build(format!("junction '{}' has no initial condition", n.id))
                    })?;
                    let st = n
                        .fluid
                        .state_pt(pr, t)
                        .map_err(|e| NetError::state(&format!("junction '{}'", n.id), e))?;
                    y[n.off] = st.rho * volume;
                    y[n.off + 1] = st.rho * volume * st.e;
                }
                NodeKind::Tank(tk) => {
                    y[n.off] = tk.m_l0;
                    y[n.off + 1] = tk.t_l0;
                    y[n.off + 2] = tk.m_g0;
                    y[n.off + 3] = tk.u_g0;
                }
                _ => {}
            }
        }
        Ok(y)
    }

    /// Write a cell's conservative state from a thermodynamic state and velocity.
    pub fn set_cell(&self, y: &mut [f64], pipe: usize, i: usize, st: &State, u: f64) {
        let o = self.pipes[pipe].off + 3 * i;
        y[o] = st.rho;
        y[o + 1] = st.rho * u;
        y[o + 2] = st.rho * (st.e + 0.5 * u * u);
    }

    /// Typical magnitudes of each state variable, for Newton and error norms.
    pub fn scales(&self, y: &[f64]) -> Vec<f64> {
        let mut s = vec![1.0; self.n_state];
        for p in &self.pipes {
            for i in 0..p.n {
                let o = p.off + 3 * i;
                let rho = y[o].abs().max(1e-300);
                let c2 = p
                    .fluid
                    .state(y[o], y[o + 2] / rho - 0.5 * (y[o + 1] / rho).powi(2))
                    .map(|st| st.c * st.c)
                    .unwrap_or(1.0e5);
                s[o] = rho;
                s[o + 1] = rho * c2.sqrt();
                s[o + 2] = rho * c2;
            }
        }
        for n in &self.nodes {
            match n.kind {
                NodeKind::Junction { .. } => {
                    let m = y[n.off].abs().max(1e-300);
                    s[n.off] = m;
                    s[n.off + 1] = y[n.off + 1].abs().max(m * 1.0e5);
                }
                NodeKind::Tank(_) => {
                    let mg = y[n.off + 2].abs().max(1e-300);
                    s[n.off] = y[n.off].abs().max(mg);
                    s[n.off + 1] = y[n.off + 1].abs().max(1.0);
                    s[n.off + 2] = mg;
                    s[n.off + 3] = y[n.off + 3].abs().max(mg * 1.0e5);
                }
                _ => {}
            }
        }
        for b in &self.branches {
            // sonic flow ρ c C_dA_max of an adjacent state, the analogue of the
            // ρc floor of pipe momentum
            let rho_c = b.sides.iter().find_map(|l| self.side_rho_c(y, *l));
            let (rho, c) = rho_c.unwrap_or((1.0e3, 1.0e3));
            s[b.off] = y[b.off].abs().max(rho * c * b.cda_max);
        }
        s
    }

    /// Density and sound speed next to a branch side (for scales only).
    fn side_rho_c(&self, y: &[f64], link: Link) -> Option<(f64, f64)> {
        match link {
            Link::PipeEnd { pipe, end } => {
                let p = &self.pipes[pipe];
                let o = p.off + 3 * p.end_cell(end);
                let rho = y[o];
                let st = p
                    .fluid
                    .state(rho, y[o + 2] / rho - 0.5 * (y[o + 1] / rho).powi(2))
                    .ok()?;
                Some((rho, st.c))
            }
            Link::Node { node, .. } => {
                let n = &self.nodes[node];
                match &n.kind {
                    NodeKind::Junction { volume } => {
                        let st = n
                            .fluid
                            .state(y[n.off] / volume, y[n.off + 1] / y[n.off])
                            .ok()?;
                        Some((st.rho, st.c))
                    }
                    NodeKind::Tank(t) => Some((t.rho_ref, t.c_ref)),
                    _ => None,
                }
            }
            _ => None,
        }
    }

    /// Mass in the conservation domain: cells, junctions, tank contents.
    pub fn total_mass(&self, y: &[f64]) -> f64 {
        let mut m = 0.0;
        for p in &self.pipes {
            for i in 0..p.n {
                m += y[p.off + 3 * i] * p.vol[i];
            }
        }
        for n in &self.nodes {
            match n.kind {
                NodeKind::Junction { .. } => m += y[n.off],
                NodeKind::Tank(_) => m += y[n.off] + y[n.off + 2],
                _ => {}
            }
        }
        m
    }

    /// Energy in the conservation domain: cells, junctions, tank ullage gas
    /// (tank liquid energy is not a state, spec 02 §5).
    pub fn total_energy(&self, y: &[f64]) -> f64 {
        let mut e = 0.0;
        for p in &self.pipes {
            for i in 0..p.n {
                e += y[p.off + 3 * i + 2] * p.vol[i];
            }
        }
        for n in &self.nodes {
            match n.kind {
                NodeKind::Junction { .. } => e += y[n.off + 1],
                NodeKind::Tank(_) => e += y[n.off + 3],
                _ => {}
            }
        }
        e
    }

    pub fn pipe_index(&self, id: &str) -> Option<usize> {
        self.pipes.iter().position(|p| p.id == id)
    }
    pub fn node_index(&self, id: &str) -> Option<usize> {
        self.nodes.iter().position(|p| p.id == id)
    }
    pub fn branch_index(&self, id: &str) -> Option<usize> {
        self.branches.iter().position(|p| p.id == id)
    }
}
