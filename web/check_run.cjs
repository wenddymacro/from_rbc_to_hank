// 用网页求解器运行 variants.csv 中的方案，结果写成 JSON，由 check_run.py 与 Dynare 的结果比较。
const fs = require("fs"), path = require("path");
global.Dyn = require("./static/dynare.js"); require("./static/matlab.js");
if (fs.existsSync(path.join(__dirname, "static/hank.js"))) require("./static/hank.js");
Dyn.lang = process.env.WEB_LANG || "zh";
const folder = path.join(__dirname, "../replication/dynare", Dyn.lang), files = {};
for (const f of fs.readdirSync(folder)) files[f] = fs.readFileSync(path.join(folder, f), "utf8");
const jobs = JSON.parse(fs.readFileSync(0, "utf8"));
for (const [name, file, options] of jobs) {
  const t = performance.now();
  try { const r = Dyn.run(files, file + ".mod", Dyn.defines(options)); process.stdout.write(JSON.stringify({ name, ms: Math.round(performance.now() - t), ...r }) + "\n"); }
  catch (e) { process.stdout.write(JSON.stringify({ name, ms: Math.round(performance.now() - t), error: e instanceof Dyn.ModError ? e.message : e.stack }) + "\n"); }
}
