import { defineConfig } from 'vite'
// base './': the site works in any folder, such as https://zalo.github.io/fieldkit/
export default defineConfig({ base: './', resolve: { dedupe: ['three'] }, worker: { format: 'es' }, build: { target: 'esnext', assetsInlineLimit: 0, chunkSizeWarningLimit: 1200, rollupOptions: { input: { main: 'index.html', design: 'design.html' } } }, optimizeDeps: { include: ['three/webgpu', 'three/tsl', 'three/addons/controls/OrbitControls.js'] }, server: { fs: { allow: ['..'] }, host: '127.0.0.1' } })
