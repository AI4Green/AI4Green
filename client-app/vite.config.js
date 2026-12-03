import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import tsconfigPaths from "vite-tsconfig-paths";
import path from "path";

export default defineConfig({
  plugins: [react(), tsconfigPaths()],
  base: "/spa/",
  build: {
    outDir: path.resolve(__dirname, "../Webapp/sources/static/spa"),
    emptyOutDir: true,
    manifest: true,

    rollupOptions: {
      input: {
        app: path.resolve(__dirname, "index.html"),
        reactionPage: path.resolve(__dirname, "src/entries/reaction-page.jsx"),
      },
    },
  },
  server: {
    port: 8000,
  },
});
