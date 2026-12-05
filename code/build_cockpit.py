"""把 cockpit_data.json 组装成自包含的交互式驾驶舱页面。"""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = (ROOT / "cockpit_data.json").read_text(encoding="utf-8")

HTML = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>证据驾驶舱 · 森林碳储量</title>
<style>
  * { box-sizing: border-box; }
  body { margin:0; background:#0b1220; color:#e5e7eb;
         font-family: "Segoe UI", "Microsoft YaHei", system-ui, sans-serif; }
  .wrap { display:flex; height:100vh; }
  .left { flex:1; position:relative; padding:18px 10px 18px 22px; }
  .right { width:390px; background:#111a2e; padding:22px 24px; overflow:auto;
           border-left:1px solid #1f2b45; }
  h1 { font-size:19px; margin:0 0 2px; font-weight:650; letter-spacing:.3px; }
  .sub { color:#8fa3c7; font-size:12.5px; margin-bottom:14px; }
  canvas { width:100%; height:calc(100vh - 90px); border-radius:10px;
           background:#0e1628; display:block; }
  .badge { display:inline-block; padding:4px 10px; border-radius:999px;
           font-size:12px; font-weight:600; }
  .red { background:#3b1218; color:#f87171; border:1px solid #7f1d1d; }
  .amber { background:#3a2a10; color:#fbbf24; border:1px solid #92400e; }
  .green { background:#0f2e1d; color:#4ade80; border:1px solid #166534; }
  .big { font-size:40px; font-weight:700; line-height:1.1; margin:10px 0 2px; }
  .unit { font-size:15px; color:#9fb0d0; font-weight:500; }
  .row { display:flex; justify-content:space-between; font-size:13px;
         padding:7px 0; border-bottom:1px dashed #24324f; }
  .row span:first-child { color:#93a6c9; }
  .track { position:relative; height:22px; background:#1a2540; border-radius:6px;
           margin:14px 0 6px; overflow:hidden; }
  .fill { position:absolute; left:0; top:0; bottom:0; border-radius:6px;
          transition:width .12s linear; }
  .thr { position:absolute; top:-4px; bottom:-4px; width:2px; background:#f59e0b; }
  .scale { display:flex; justify-content:space-between; color:#64748b; font-size:11px; }
  input[type=range] { width:100%; accent-color:#38bdf8; margin:16px 0 4px; }
  .btns { display:flex; gap:6px; margin:8px 0 14px; }
  button { flex:1; background:#1b2842; color:#cbd5e1; border:1px solid #2b3b5c;
           border-radius:7px; padding:6px 0; font-size:12px; cursor:pointer; }
  button:hover { background:#24345a; }
  button.on { background:#1d4ed8; border-color:#1d4ed8; color:#fff; }
  .note { font-size:11.5px; color:#7f8fab; line-height:1.6; margin-top:14px; }
  .legend { position:absolute; left:34px; bottom:28px; background:rgba(10,16,30,.78);
            padding:8px 10px; border-radius:8px; font-size:11px; color:#a8b7d4; }
  .ramp { width:170px; height:8px; border-radius:4px; margin-top:5px;
          background:linear-gradient(90deg,#1b3a2b,#166534,#4d7c0f,#a16207,#b45309,#7f1d1d); }
</style>
</head>
<body>
<div class="wrap">
  <div class="left">
    <h1>证据驾驶舱 · 森林碳储量</h1>
    <div class="sub">1 km 生物量图 · 空间均衡样地布点 · 95% 区间实时推演</div>
    <canvas id="map"></canvas>
    <div class="legend">预测生物量 Mg/ha
      <div class="ramp"></div>
      <div style="display:flex;justify-content:space-between;width:170px;margin-top:2px;">
        <span>0</span><span>120</span><span>240+</span></div>
    </div>
  </div>
  <div class="right">
    <div id="verdict" class="badge red">不能签发</div>
    <div class="big"><span id="hw">17.8</span><span class="unit">%</span></div>
    <div style="color:#8fa3c7;font-size:12.5px;margin-bottom:12px;">
      当前证据的真实 95% 区间半宽</div>

    <div class="row"><span>现有 GEDI 轨道</span><span id="gedi">101 条 · ±17.8%</span></div>
    <div class="row"><span>新增独立样地</span><span id="np">0 块</span></div>
    <div class="row"><span>仅样地（保守口径）</span><span id="hp">—</span></div>
    <div class="row"><span>样地 + GEDI</span><span id="hc">±17.8%</span></div>
    <div class="row"><span>预算（约 750 美元/块）</span><span id="cost">$0</span></div>

    <div class="track">
      <div id="fill" class="fill" style="width:50%;background:#ef4444;"></div>
      <div class="thr" style="left:28.57%"></div>
    </div>
    <div class="scale"><span>±0%</span><span>±10% 签发线</span><span>±35%</span></div>

    <input id="slider" type="range" min="0" max="400" step="5" value="0">
    <div class="btns">
      <button data-n="0" class="on">0</button>
      <button data-n="100">100</button>
      <button data-n="200">200</button>
      <button data-n="300">300</button>
      <button data-n="400">400</button>
    </div>

    <div class="note">
      布点为空间均衡序列（先补离现有足迹最远处，再最远点采样），略优于规则网格。
      区间为设计下限：假设残差二阶平稳、变程 30 km、块金 4498；未含样地测量误差与
      模型系统偏差。<br><br>
      红色 = 仅样地口径过不了 ±10%；琥珀 = 仅叠加 GEDI 校正后过线，但依赖
      “GEDI 校正无偏”这一强假设；绿色 = 独立样地自身过线。
    </div>
  </div>
</div>
<script>
const D = __DATA__;
const M = D.meta;
const cv = document.getElementById('map');
const ctx = cv.getContext('2d');
const dpr = window.devicePixelRatio || 1;
let W = 0, H = 0, base = null;

function resize() {
  W = cv.clientWidth; H = cv.clientHeight;
  cv.width = W * dpr; cv.height = H * dpr;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  base = document.createElement('canvas');
  base.width = W * dpr; base.height = H * dpr;
  const b = base.getContext('2d');
  b.setTransform(dpr, 0, 0, dpr, 0, 0);
  drawBase(b);
  render();
}

function color(v) {
  if (v === null || v === undefined) return '#141d31';
  const stops = [[0,'#1b3a2b'],[40,'#14532d'],[80,'#166534'],[120,'#4d7c0f'],
                 [160,'#a16207'],[200,'#b45309'],[240,'#7f1d1d']];
  let a = stops[0], c = stops[stops.length-1];
  for (let i=0;i<stops.length-1;i++) {
    if (v >= stops[i][0] && v <= stops[i+1][0]) { a = stops[i]; c = stops[i+1]; break; }
  }
  const t = Math.max(0, Math.min(1, (v-a[0])/(c[0]-a[0]||1)));
  const p = h => [parseInt(h.slice(1,3),16), parseInt(h.slice(3,5),16), parseInt(h.slice(5,7),16)];
  const A = p(a[1]), C = p(c[1]);
  return `rgb(${Math.round(A[0]+(C[0]-A[0])*t)},${Math.round(A[1]+(C[1]-A[1])*t)},${Math.round(A[2]+(C[2]-A[2])*t)})`;
}

function drawBase(g) {
  const cw = W / M.nx, ch = H / M.ny;
  for (let r=0;r<M.ny;r++) for (let c=0;c<M.nx;c++) {
    g.fillStyle = color(D.values[r*M.nx+c]);
    g.fillRect(c*cw, r*ch, Math.ceil(cw), Math.ceil(ch));
  }
  g.strokeStyle = 'rgba(148,163,184,.35)';
  g.lineWidth = 1.2;
  g.strokeRect(.5,.5,W-1,H-1);
}

function interp(n) {
  const C = D.curve;
  for (let i=0;i<C.length-1;i++) {
    if (n >= C[i][0] && n <= C[i+1][0]) {
      const t = (n-C[i][0])/(C[i+1][0]-C[i][0]||1);
      return [C[i][1]+(C[i+1][1]-C[i][1])*t, C[i][2]+(C[i+1][2]-C[i][2])*t];
    }
  }
  return [C[C.length-1][1], C[C.length-1][2]];
}

function render() {
  const n = +document.getElementById('slider').value;
  ctx.clearRect(0,0,W,H);
  if (base) ctx.drawImage(base, 0, 0, W, H);
  const cw = W / M.nx, ch = H / M.ny;
  for (let i=0;i<n;i++) {
    const p = D.points[i];
    const x = (p[0]-M.lon0)/(M.lon1-M.lon0)*W;
    const y = (M.lat1-p[1])/(M.lat1-M.lat0)*H;
    ctx.beginPath();
    ctx.arc(x, y, i===n-1?4.2:3.1, 0, Math.PI*2);
    ctx.fillStyle = i===n-1 ? '#fbbf24' : '#f8fafc';
    ctx.fill();
    ctx.lineWidth = 1.4; ctx.strokeStyle = '#0b1220'; ctx.stroke();
  }
  const [hp, hc] = interp(n);
  document.getElementById('np').textContent = n + ' 块';
  document.getElementById('hp').textContent = n ? '±'+(hp*100).toFixed(1)+'%' : '—';
  document.getElementById('hc').textContent = '±'+(hc*100).toFixed(1)+'%';
  document.getElementById('cost').textContent = '$' + (n*M.cost_per_plot).toLocaleString();
  const primary = n ? hp : M.gedi_hw;
  document.getElementById('hw').textContent = (primary*100).toFixed(1);
  const fill = document.getElementById('fill');
  fill.style.width = Math.min(100, primary/0.35*100) + '%';
  const v = document.getElementById('verdict');
  if (primary <= 0.10) {
    v.className = 'badge green'; v.textContent = '可签发（独立样地）';
    fill.style.background = '#22c55e';
  } else if (hc <= 0.10) {
    v.className = 'badge amber'; v.textContent = '存疑：叠加 GEDI 才过线';
    fill.style.background = '#f59e0b';
  } else {
    v.className = 'badge red'; v.textContent = '不能签发';
    fill.style.background = '#ef4444';
  }
  document.querySelectorAll('.btns button').forEach(b =>
    b.classList.toggle('on', +b.dataset.n === n));
}

document.getElementById('slider').addEventListener('input', render);
document.querySelectorAll('.btns button').forEach(b =>
  b.addEventListener('click', () => {
    document.getElementById('slider').value = b.dataset.n; render();
  }));
window.addEventListener('resize', resize);
resize();
</script>
</body>
</html>
"""

out = ROOT / "驾驶舱.html"
out.write_text(HTML.replace("__DATA__", DATA), encoding="utf-8")
print(f"已写出 {out}（{out.stat().st_size/1024:.0f} KB）")
