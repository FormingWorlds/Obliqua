// Model tree of the Reference overview (reference/index.md): every box is a model or a limit, every line one
// simplifying assumption. The data is the JSON in <script class="tt-data"> next to each <div class="tt-tree">.
// Colours are the CSS variables of results.css, so the tree follows the light and the dark theme.
document.addEventListener("DOMContentLoaded", () => {
  const NS = "http://www.w3.org/2000/svg";
  const W = 162, H = 46, DX = 16, DY = 96, PAD = 8;       // box size, gaps between columns and rows, margin

  const svgEl = (parent, name, attrs, text) => {
    const el = document.createElementNS(NS, name);
    for (const k in attrs) el.setAttribute(k, attrs[k]);
    if (text !== undefined) el.textContent = text;
    return parent.appendChild(el);
  };
  const htmlEl = (parent, name, cls, text) => {
    const el = document.createElement(name);
    if (cls) el.className = cls;
    if (text !== undefined) el.textContent = text;
    return parent.appendChild(el);
  };

  // URL of a documentation page ("reference/solid/solid0d"): the sidebar link to it, so that both the pretty and
  // the plain URLs of Documenter work; without a match, the plain URL relative to the site root
  function pageURL(path) {
    const end = new RegExp("/" + path.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + "(\\.html|/|/index\\.html)?$");
    for (const a of document.querySelectorAll("nav a.tocitem, .docs-menu a"))
      if (end.test(a.href.split("#")[0])) return a.href.split("#")[0];
    const base = typeof documenterBaseURL === "string" ? documenterBaseURL : "..";
    return base + "/" + path + ".html";
  }

  // top-down tidy layout: each subtree is shifted right only as far as its contour (leftmost and rightmost box per
  // depth) needs to clear its left siblings, so subtrees of different depth share columns; a parent sits centred
  // over its first and last child
  function layout(nodes, root) {
    const kids = (n) => n.children || [];
    const sub = (n, depth) => {
      n.depth = depth;
      const cont = { [depth]: [0, 0] };              // depth -> [min, max] of x, relative to n
      if (!kids(n).length) return cont;
      const acc = {};
      let prev = -1;
      kids(n).forEach((c) => {
        const cc = sub(c, depth + 1);
        let o = prev + 1;                              // the first child at 0, the others right of their sibling
        for (const d in cc) if (d in acc) o = Math.max(o, acc[d][1] - cc[d][0] + 1);
        c.off = o; prev = o;
        for (const d in cc) acc[d] = d in acc ? [Math.min(acc[d][0], cc[d][0] + o), cc[d][1] + o]
                                              : [cc[d][0] + o, cc[d][1] + o];
      });
      const mid = (kids(n)[0].off + kids(n)[kids(n).length - 1].off) / 2;
      kids(n).forEach((c) => (c.off -= mid));
      for (const d in acc) cont[d] = [acc[d][0] - mid, acc[d][1] - mid];
      return cont;
    };
    const cont = sub(root, 0);
    const lo = Math.min(...Object.values(cont).map((v) => v[0]));
    const place = (n, x) => { n.x = x; kids(n).forEach((c) => place(c, x + c.off)); };
    place(root, -lo);
    return { cols: Math.max(...Object.values(cont).map((v) => v[1])) - lo + 1, rows: Object.keys(cont).length };
  }

  // tooltip body: summary, then labelled lists (keys, literature, tests)
  function fill(tip, item) {
    tip.replaceChildren();
    htmlEl(tip, "b", "", item.title || item.label);
    if (item.tag) htmlEl(tip, "i", "tt-tag", item.tag);  // the physics the model keeps
    if (item.text) htmlEl(tip, "p", "", item.text);
    for (const [key, name] of [["keys", "Settings"], ["refs", "Literature"], ["tests", "Tests"]]) {
      if (!item[key] || !item[key].length) continue;
      htmlEl(tip, "small", "", name);
      const ul = htmlEl(tip, "ul");
      item[key].forEach((s) => htmlEl(ul, "li", "", s));
    }
    if (item.page) htmlEl(tip, "small", "tt-go", "Click to open the page");
  }

  // place the tip in the window (fixed), so it never enlarges or scrolls the tree box: centred on the target,
  // below it, above when the window has no room below
  function show(box, tip, item, target) {
    fill(tip, item);
    tip.hidden = false;
    const t = target.getBoundingClientRect(), vw = document.documentElement.clientWidth, vh = window.innerHeight;
    const left = Math.max(4, Math.min(t.left + t.width / 2 - tip.offsetWidth / 2, vw - tip.offsetWidth - 4));
    const below = t.bottom + 6, above = t.top - tip.offsetHeight - 6;
    tip.style.left = left + "px";
    tip.style.top = (below + tip.offsetHeight > vh && above > 0 ? above : below) + "px";
  }

  // one line of text per box row, wrapped at spaces to the box width
  function wrap(text, max) {
    const out = [];
    let line = "";
    for (const w of String(text).split(" ")) {
      if (line && (line + " " + w).length > max) { out.push(line); line = w; } else line = line ? line + " " + w : w;
    }
    if (line) out.push(line);
    return out;
  }

  function tree(box, data) {
    const nodes = {};
    data.nodes.forEach((n) => (nodes[n.id] = n));
    data.nodes.forEach((n) => { if (n.parent) (nodes[n.parent].children ||= []).push(n); });
    const root = data.nodes.find((n) => !n.parent);
    const { cols, rows } = layout(nodes, root);
    const width = cols * (W + DX) - DX + 2 * PAD, height = rows * DY - (DY - H) + 2 * PAD;
    const X = (n) => PAD + n.x * (W + DX), Y = (n) => PAD + n.depth * DY;

    const svg = svgEl(box, "svg", { viewBox: `0 0 ${width} ${height}`, width, height, role: "group",
                                     "aria-label": data.label || "Model tree" });
    const tip = htmlEl(box, "div", "tt-tip");
    tip.hidden = true;
    const hide = () => (tip.hidden = true);
    document.addEventListener("scroll", hide, { capture: true, passive: true });  // any scrolling ancestor
    const hover = (el, item) => {
      el.addEventListener("mouseenter", () => show(box, tip, item, el));
      el.addEventListener("focus", () => show(box, tip, item, el));
      el.addEventListener("mouseleave", hide);
      el.addEventListener("blur", hide);
    };

    // lines first (below the boxes), each with its assumption as a label: near the child on the line from the
    // parent of the layout (`parent`), at the middle of a line from a second parent (`also`)
    const lines = svgEl(svg, "g", { class: "tt-lines" });
    const edge = (p, n, e, primary) => {
      const x0 = X(p) + W / 2, y0 = Y(p) + H, x1 = X(n) + W / 2, y1 = Y(n), ym = (y0 + y1) / 2;
      svgEl(lines, "path", { d: `M${x0},${y0} C${x0},${ym} ${x1},${ym} ${x1},${y1}`,
                             class: "tt-line" + (n.kind ? " tt-" + n.kind : "") + (primary ? "" : " tt-also") });
      if (!e.via) return;
      const g = svgEl(lines, "g", { class: "tt-via", tabindex: 0, role: "note", "aria-label": e.via });
      const txt = wrap(e.via, 22);
      const lx = primary ? x1 : (x0 + x1) / 2;
      const ly = primary ? y1 - 14 - (txt.length - 1) * 11 : ym + 4 - (txt.length - 1) * 5.5;
      const t = svgEl(g, "text", { x: lx, y: ly, "text-anchor": "middle" });
      txt.forEach((s, i) => svgEl(t, "tspan", { x: lx, dy: i ? 11 : 0 }, s));
      const bb = t.getBBox();
      g.insertBefore(svgEl(g, "rect", { x: bb.x - 4, y: bb.y - 1.5, width: bb.width + 8, height: bb.height + 3,
                                         rx: 4 }), t);
      hover(g, { title: e.via, text: e.why, keys: e.viaKeys });
    };
    data.nodes.forEach((n) => {
      if (n.parent) edge(nodes[n.parent], n, n, true);
      (n.also || []).forEach((e) => edge(nodes[e.from], n, e, false));
    });

    // boxes: a link where the model has a page
    data.nodes.forEach((n) => {
      const href = n.page ? pageURL(n.page) + (n.anchor ? "#" + n.anchor : "") : null;
      const g = href ? svgEl(svg, "a", { href, class: "tt-node tt-" + (n.kind || "solver") })
                     : svgEl(svg, "g", { class: "tt-node tt-" + (n.kind || "solver"), tabindex: 0 });
      g.setAttribute("aria-label", n.title + (n.sub ? ", " + n.sub : ""));
      svgEl(g, "rect", { x: X(n), y: Y(n), width: W, height: H, rx: 6 });
      const t = svgEl(g, "text", { x: X(n) + W / 2, y: Y(n) + (n.sub ? 19 : 27), "text-anchor": "middle",
                                   class: "tt-title" }, n.title);
      if (n.sub) svgEl(g, "text", { x: X(n) + W / 2, y: Y(n) + 35, "text-anchor": "middle", class: "tt-sub" }, n.sub);
      hover(g, n);
    });
  }

  document.querySelectorAll(".tt-tree").forEach((box) => {
    const src = box.parentElement.querySelector(`script.tt-data[data-for="${box.id}"]`);
    if (src) tree(box, JSON.parse(src.textContent));
  });
});
