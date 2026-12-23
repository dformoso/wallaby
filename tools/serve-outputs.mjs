// Serves a folder over http on this PC only (127.0.0.1), read-only, so that the results pages can be opened in the browser pane while Docker is
// not running. It answers on the address of the wallaby-static container, so the links in outputs/website_redo/NOTES.md work as they are.
//
//   node tools/serve-outputs.mjs [port = 8770] [folder = outputs]
//
// Stop it with Ctrl+C, or with Stop-Process on the process id that Start-Process gave. Folders and files whose name starts with a dot (the reads
// that wait in outputs/.reads, outputs/.host) are not served. Nothing is cached, so that a page that was rebuilt is the page that opens.
import { createServer } from "node:http";
import { createReadStream, statSync } from "node:fs";
import { extname, join, normalize, resolve, sep } from "node:path";

const port = Number(process.argv[2] ?? 8770);
const root = resolve(process.argv[3] ?? "outputs");
const TYPES = {
  ".html": "text/html; charset=utf-8", ".json": "application/json", ".csv": "text/csv; charset=utf-8", ".txt": "text/plain; charset=utf-8",
  ".md": "text/plain; charset=utf-8", ".js": "text/javascript; charset=utf-8", ".mjs": "text/javascript; charset=utf-8", ".css": "text/css; charset=utf-8",
  ".svg": "image/svg+xml", ".png": "image/png", ".webp": "image/webp", ".jpg": "image/jpeg", ".gz": "application/gzip",
};

function reply(response, status, text = "") {
  response.writeHead(status, { "content-type": "text/plain; charset=utf-8", "cache-control": "no-store" });
  response.end(status === 200 ? undefined : text || String(status));
}

const server = createServer((request, response) => {
  if (request.method !== "GET" && request.method !== "HEAD") return reply(response, 405, "Only GET and HEAD.");
  let raw, path;
  try { raw = new URL(request.url, "http://localhost").pathname; path = decodeURIComponent(raw); } catch { return reply(response, 400, "Bad address."); }
  if (path.split("/").some(part => part.startsWith("."))) return reply(response, 404, "Not found.");
  let file = normalize(join(root, path));
  if (file !== root && !file.startsWith(root + sep)) return reply(response, 403, "Outside the folder.");
  try {
    if (statSync(file).isDirectory()) {
      // A page reads results.json and status.json from its own folder by a relative address, so the folder's address must end in a slash
      if (!raw.endsWith("/")) { response.writeHead(301, { location: raw + "/", "cache-control": "no-store" }); return response.end(); }
      file = join(file, "index.html");
    }
    const size = statSync(file).size;
    response.writeHead(200, { "content-type": TYPES[extname(file).toLowerCase()] ?? "application/octet-stream", "content-length": size, "cache-control": "no-store" });
    if (request.method === "HEAD") return response.end();
    createReadStream(file).on("error", () => response.destroy()).pipe(response);
  } catch {
    reply(response, 404, "Not found.");
  }
});

server.on("error", error => { console.error(error.code === "EADDRINUSE" ? `Port ${port} is already in use (the wallaby-static container, or another copy of this).` : error.message); process.exit(1); });
server.listen(port, "127.0.0.1", () => console.log(`Serving ${root} at http://127.0.0.1:${port}/  (this PC only; Ctrl+C stops it)`));
