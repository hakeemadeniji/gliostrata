// Renders gliostrata-signal.html frame by frame in headless Chrome and encodes an MP4 with ffmpeg.
// Usage: node render.mjs <html> <out.mp4|stills-dir> <width> <height> [--stills=t1,t2,...] [--fps=30]
import { spawn } from "node:child_process";
import { pathToFileURL } from "node:url";
import fs from "node:fs";
import path from "node:path";
import os from "node:os";

const [html, out, W, H, ...rest] = process.argv.slice(2);
const opt = Object.fromEntries(rest.map((a) => a.replace(/^--/, "").split("=")));
const fps = Number(opt.fps || 30);
const CHROME = "C:/Program Files/Google/Chrome/Application/chrome.exe";
const port = 9300 + Math.floor(Math.random() * 600);
const prof = fs.mkdtempSync(path.join(os.tmpdir(), "gliostrata-render-"));
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

const chrome = spawn(CHROME, ["--headless=new", `--remote-debugging-port=${port}`, `--user-data-dir=${prof}`,
  "--hide-scrollbars", "--mute-audio", "--no-first-run", "--no-default-browser-check", `--window-size=${W},${H}`, "about:blank"], { stdio: "ignore" });

async function json(p, method = "GET") {
  for (let i = 0; i < 150; i++) {
    try { const r = await fetch(`http://127.0.0.1:${port}${p}`, { method }); if (r.ok) return r.json(); } catch {}
    await sleep(200);
  }
  throw new Error("Chrome did not answer on " + p);
}

try {
  await json("/json/version");
  const tgt = await json("/json/new?about:blank", "PUT");
  const ws = new WebSocket(tgt.webSocketDebuggerUrl);
  await new Promise((r, j) => { ws.addEventListener("open", r, { once: true }); ws.addEventListener("error", j, { once: true }); });
  let id = 0; const pend = new Map();
  ws.addEventListener("message", (e) => { const m = JSON.parse(e.data); if (m.id && pend.has(m.id)) { const { res, rej } = pend.get(m.id); pend.delete(m.id); m.error ? rej(new Error(JSON.stringify(m.error))) : res(m.result); } });
  const send = (method, params = {}) => new Promise((res, rej) => { const i = ++id; pend.set(i, { res, rej }); ws.send(JSON.stringify({ id: i, method, params })); });
  const evalv = async (expression, awaitPromise = false) => {
    const r = await send("Runtime.evaluate", { expression, awaitPromise, returnByValue: true });
    if (r.exceptionDetails) throw new Error(JSON.stringify(r.exceptionDetails));
    return r.result.value;
  };

  await send("Emulation.setDeviceMetricsOverride", { width: +W, height: +H, deviceScaleFactor: 1, mobile: false });
  await send("Page.enable");
  const url = pathToFileURL(path.resolve(html)).href + `?export=1&w=${W}&h=${H}`;
  await send("Page.navigate", { url });
  let ready = false;
  for (let i = 0; i < 150 && !ready; i++) { await sleep(200); try { ready = await evalv("window.GLIO ? GLIO.ready.then(() => true) : false", true); } catch {} }
  if (!ready) throw new Error("page never became ready");
  const dur = await evalv("GLIO.dur");
  const grab = async (t) => Buffer.from((await evalv(`GLIO.frame(${t.toFixed(5)})`)).split(",")[1], "base64");

  if (opt.stills) {
    fs.mkdirSync(out, { recursive: true });
    for (const s of opt.stills.split(",")) fs.writeFileSync(path.join(out, `still_${W}x${H}_${s}.png`), await grab(Number(s)));
    console.log("stills written to", out);
  } else {
    const N = Math.round(dur * fps);
    const ff = spawn("ffmpeg", ["-y", "-loglevel", "error", "-f", "image2pipe", "-framerate", String(fps), "-c:v", "png", "-i", "-",
      "-c:v", "libx264", "-preset", "slow", "-crf", "14", "-pix_fmt", "yuv420p", "-movflags", "+faststart", out], { stdio: ["pipe", "ignore", "inherit"] });
    const t0 = Date.now();
    for (let f = 0; f < N; f++) {
      const buf = await grab(f / fps);
      if (!ff.stdin.write(buf)) await new Promise((r) => ff.stdin.once("drain", r));
      if (f % 300 === 0) console.log(`frame ${f}/${N}  ${((Date.now() - t0) / 1000).toFixed(0)}s`);
    }
    ff.stdin.end();
    const code = await new Promise((r) => ff.on("close", r));
    console.log(code === 0 ? `done ${out} (${N} frames, ${dur}s)` : `ffmpeg exited ${code}`);
  }
  ws.close();
} finally {
  chrome.kill();
  await sleep(500);
  try { fs.rmSync(prof, { recursive: true, force: true }); } catch {}
}
