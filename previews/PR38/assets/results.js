// Charts of the page "Latest results" (docs/results_page.jl): the time of a suite at each change of main relative to its
// first entry. Colours are CSS variables (results.css), so the charts follow the light and the dark theme.
document.addEventListener("DOMContentLoaded", () => {
  const source = document.getElementById("ob-data");
  if (!source) return;
  const data = JSON.parse(source.textContent);
  const n = data.entries.length;
  const label = (e) => (e.pr ? "#" + e.pr : e.sha.slice(0, 7));

  const svgNode = (parent, name, attrs, text) => {
    const el = document.createElementNS("http://www.w3.org/2000/svg", name);
    for (const k in attrs) el.setAttribute(k, attrs[k]);
    if (text !== undefined) el.textContent = text;
    return parent.appendChild(el);
  };
  const node = (parent, name, cls, text) => {
    const el = document.createElement(name);
    if (cls) el.className = cls;
    if (text !== undefined) el.textContent = text;
    return parent.appendChild(el);
  };

  function chart(box) {
    const names = box.dataset.suites.split(",");
    // one point per change: [time, low, high, step] or null
    const series = names.map((s, k) => ({ name: s, color: `var(--ob-s${k + 1})`, points: data.suites[s] }));
    const title = node(box, "div", "ob-title");
    node(title, "div", "", "Time relative to the first entry, lower is faster");
    if (series.length > 1)
      series.forEach((s) => {
        const item = node(title, "span");
        node(item, "i", "ob-key").style.background = s.color;
        item.append(s.name);
      });
    const svg = box.appendChild(document.createElementNS("http://www.w3.org/2000/svg", "svg"));
    svg.setAttribute("tabindex", "0");
    svg.setAttribute("role", "img");
    svg.setAttribute("aria-label", "Time of " + names.join(", ") + " at each change of main; arrow keys step through the changes");
    const tip = node(box, "div", "ob-tip");
    tip.hidden = true;
    let current = -1, x, hair;

    function draw() {
      const W = svg.clientWidth, H = 220, left = 44, right = 14, top = 12, bottom = 24;
      if (!W) return;                                   // inside a closed block
      svg.replaceChildren();
      svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
      const all = series.flatMap((s) => s.points).filter(Boolean);
      // at least 10 % either side, so that noise does not fill the chart
      let lo = Math.min(0.9, ...all.map((p) => p[1])), hi = Math.max(1.1, ...all.map((p) => p[2]));
      const step = [0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 50].find((s) => (hi - lo) / s <= 5) || 100;
      lo = Math.floor(lo / step + 1e-9) * step; hi = Math.ceil(hi / step - 1e-9) * step;
      const slot = (W - left - right) / n;
      x = (i) => left + (i + 0.5) * slot;
      const y = (v) => top + ((hi - v) / (hi - lo)) * (H - top - bottom);
      for (let v = lo; v < hi + step / 2; v += step) {
        const one = Math.abs(v - 1) < 1e-9;
        svgNode(svg, "line", { x1: left, x2: W - right, y1: y(v), y2: y(v), stroke: one ? "var(--ob-muted)" : "var(--ob-line)" });
        svgNode(svg, "text", { x: left - 8, y: y(v) + 4, "text-anchor": "end" }, v.toFixed(step < 0.1 || step === 0.25 ? 2 : 1));
      }
      const every = Math.ceil(n / ((W - left - right) / 56));
      data.entries.forEach((e, i) => {
        if ((n - 1 - i) % every === 0) svgNode(svg, "text", { x: x(i), y: H - 6, "text-anchor": "middle" }, label(e));
      });
      hair = svgNode(svg, "line", { y1: top, y2: H - bottom, stroke: "var(--ob-muted)", visibility: "hidden" });
      const roomy = slot > 14, bars = slot > 8 * series.length;   // a long history: smaller points, and no bars between many lines
      series.forEach((s, k) => {
        // side by side, so the error bars do not overlap
        const at = (i) => x(i) + Math.min(9, slot / (series.length + 2)) * (k - (series.length - 1) / 2);
        let path = "", pen = "M";
        s.points.forEach((p, i) => {
          if (!p) { pen = "M"; return; }
          path += `${pen}${at(i)} ${y(p[0])}`; pen = "L";
          if (bars || series.length === 1) svgNode(svg, "line", { x1: at(i), x2: at(i), y1: y(p[1]), y2: y(p[2]), stroke: s.color, "stroke-opacity": 0.5, "stroke-width": 2 });
        });
        svgNode(svg, "path", { d: path, fill: "none", stroke: s.color, "stroke-width": 2, "stroke-linejoin": "round" });
        s.points.forEach((p, i) => p && svgNode(svg, "circle", { cx: at(i), cy: y(p[0]), r: roomy ? 4 : 2, fill: s.color, stroke: roomy ? "var(--ob-card)" : "none" }));
      });
      if (current >= 0) show(current);
    }

    function show(i) {
      current = i;
      const e = data.entries[i];
      hair.setAttribute("x1", x(i)); hair.setAttribute("x2", x(i)); hair.setAttribute("visibility", "visible");
      tip.replaceChildren();
      node(tip, "p", "", `${label(e)} · ${e.date.slice(0, 10)}`);
      node(tip, "p", "", e.subject);
      series.forEach((s) => {
        const p = s.points[i];
        if (!p) return;
        const row = node(tip, "div");
        node(row, "i", "ob-key").style.background = s.color;
        node(row, "b", "", "×" + p[0].toFixed(2));
        if (series.length > 1) row.append(s.name);
        const change = (p[3] - 1) * 100;
        node(row, "small", "", `${p[1].toFixed(2)} to ${p[2].toFixed(2)}, this change ${change < 0 ? "−" : "+"}${Math.abs(change).toFixed(1)} %`);
      });
      tip.hidden = false;
      // beside the hairline, on the side with room
      const w = tip.offsetWidth, W = svg.clientWidth;
      tip.style.left = Math.max(0, x(i) + 14 + w > W ? x(i) - w - 14 : x(i) + 14) + "px";
      tip.style.top = title.offsetHeight + 8 + "px";
      svg.style.cursor = e.pr ? "pointer" : "";
    }
    const hide = () => { current = -1; tip.hidden = true; if (hair) hair.setAttribute("visibility", "hidden"); };
    const open = () => {
      const e = data.entries[current];
      if (e && e.pr) window.open(`${data.repo}/pull/${e.pr}`, "_blank", "noopener");
    };
    const nearest = (ev) => {
      const px = ev.clientX - svg.getBoundingClientRect().left;
      show(Math.max(0, Math.min(n - 1, Math.round((px - x(0)) / (n > 1 ? x(1) - x(0) : 1)))));
    };
    svg.addEventListener("pointermove", nearest);
    svg.addEventListener("pointerdown", nearest);
    svg.addEventListener("pointerleave", hide);
    svg.addEventListener("click", open);
    svg.addEventListener("focus", () => svg.matches(":focus-visible") && show(n - 1));
    svg.addEventListener("blur", hide);
    svg.addEventListener("keydown", (ev) => {
      if (ev.key === "ArrowLeft") show(Math.max(0, current - 1));
      else if (ev.key === "ArrowRight") show(Math.min(n - 1, current + 1));
      else if (ev.key === "Enter") open();
      else if (ev.key === "Escape") hide();
      else return;
      ev.preventDefault();
    });
    new ResizeObserver(draw).observe(svg);              // also draws when a block is opened
  }
  if (n) document.querySelectorAll(".ob-chart").forEach(chart);
});
