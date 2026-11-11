import react from "@vitejs/plugin-react";
import { defineConfig } from "vite";

// The app talks to `res serve` (local HTTP API, 127.0.0.1:7878).
export default defineConfig({
  plugins: [react()],
  server: {
    host: "127.0.0.1",
    port: 5173,
    proxy: { "/api": "http://127.0.0.1:7878" },
  },
});
