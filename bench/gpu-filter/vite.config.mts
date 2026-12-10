import { fileURLToPath } from "node:url";
import { defineConfig } from "vite";

// Standalone page for the GPU filter benchmark; see README.md. SharedArrayBuffer needs
// cross-origin isolation, hence the headers.
const repoRoot = fileURLToPath(new URL("../..", import.meta.url));

export default defineConfig({
    resolve: { alias: { "@": `${repoRoot}src` } },
    root: fileURLToPath(new URL(".", import.meta.url)),
    server: {
        port: 5199,
        strictPort: false,
        fs: { allow: [repoRoot] },
        headers: {
            "Cross-Origin-Opener-Policy": "same-origin",
            "Cross-Origin-Embedder-Policy": "require-corp",
        },
    },
    worker: { format: "es" },
});
