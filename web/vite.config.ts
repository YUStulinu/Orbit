/// <reference types="vitest/config" />
import { defineConfig } from "vite";

// In development the Go API runs separately (api/, port 8095); in production it serves web/dist.
export default defineConfig({
  server: { proxy: { "/api": "http://127.0.0.1:8095" } },
  test: { environment: "node" },
  build: { chunkSizeWarningLimit: 1000 },
});
