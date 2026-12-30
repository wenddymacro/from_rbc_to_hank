// 由 make.py 调用：把公式转成 HTML，把代码加上语法颜色。输入与输出都是 JSON。
const katex = require(process.argv[2]), { paint } = require("./static/lab.js");
const { maths, codes } = JSON.parse(require("fs").readFileSync(0, "utf8"));
const macros = { "\\E": "\\mathbb{E}", "\\dd": "\\mathrm{d}" }, bad = [];
const html = maths.map(([tex, display]) => { try { return katex.renderToString(tex, { displayMode: display, macros: { ...macros }, throwOnError: true, strict: "ignore", output: "htmlAndMathml" }); } catch (e) { bad.push(`${tex.slice(0, 120)} → ${e.message}`); return ""; } });
if (bad.length) { console.error(bad.join("\n")); process.exit(1); }
process.stdout.write(JSON.stringify({ maths: html, codes: codes.map(paint) }));
