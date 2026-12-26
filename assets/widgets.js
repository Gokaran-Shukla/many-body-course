/* Topic widgets: one function per ":::widget name args" block. Each receives (element, argString).
 * All numbers come from the formulas of the module that shows the widget. */
(function () {
  "use strict";
  const W = (window.MBWidgets = window.MBWidgets || {});
  const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
  const PI = Math.PI, EPS = 1e-9;
  const redraws = [];
  new MutationObserver(() => redraws.forEach((f) => { try { f(); } catch (e) { /* gone */ } })).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  const linspace = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
  const fx = (v, d = 2) => Number(v).toFixed(d);
  const sig = (v) => (v === 0 ? "0" : Math.abs(v) >= 1e4 || Math.abs(v) < 1e-3 ? Number(v).toExponential(1) : String(+Number(v).toPrecision(3)));

  /* frame with sliders and canvases.  ctl: [key, label, min, max, step, value, format]; plots: [[w, h], ...] */
  function frame(el, title, sub, ctl, plots, draw, extra) {
    el.innerHTML = `<div class="w-head"><span class="w-tag">Interactive</span><b>${title}</b></div><div class="muted small">${sub}</div>` +
      `<div class="w-body">${extra || ""}<div class="w-ctl"></div><div class="${plots.length > 1 ? "w-grid2" : ""} w-plots"></div><p class="w-say"></p></div>`;
    const v = {}, box = el.querySelector(".w-ctl"), outs = [];
    ctl.forEach(([k, label, lo, hi, st, val, f]) => {
      v[k] = val;
      const id = "w" + Math.random().toString(36).slice(2);
      box.insertAdjacentHTML("beforeend", `<label for="${id}">${label}</label><input id="${id}" type="range" min="${lo}" max="${hi}" step="${st}" value="${val}"><b></b>`);
      const inp = box.querySelector("#" + id), out = inp.nextElementSibling, show = () => { out.textContent = f ? f(v[k]) : fx(v[k]); };
      outs.push(show);
      inp.addEventListener("input", () => { v[k] = +inp.value; show(); go(); });
    });
    const cs = plots.map(([w, h, fix]) => {
      const c = document.createElement("canvas"); c.className = "w-canvas"; c.style.maxWidth = w + "px"; c.style.aspectRatio = `${w} / ${h}`;
      el.querySelector(".w-plots").appendChild(c); return { c, w, h, w0: w, h0: h, fix: fix || w < 560 };
    });
    const say = el.querySelector(".w-say");
    function go() {
      cs.forEach((p) => {
        if (!p.fix) { const a = p.c.parentElement.clientWidth || p.w0; p.w = Math.min(p.w0, Math.max(330, a)); p.h = p.h0 * Math.max(0.85, p.w / p.w0); p.c.style.aspectRatio = `${p.w} / ${p.h}`; }   // on a phone: fewer logical pixels, so labels stay readable
        const dpr = window.devicePixelRatio || 1, cw = p.c.clientWidth || p.w; p.c.width = cw * dpr; p.c.height = cw * p.h / p.w * dpr;
        p.ctx = p.c.getContext("2d"); p.ctx.setTransform(dpr * cw / p.w, 0, 0, dpr * cw / p.w, 0, 0);
      });
      say.innerHTML = draw(v, cs, go) || "";
    }
    outs.forEach((f) => f()); redraws.push(go); window.addEventListener("resize", go); go();
    return { v, go, el };
  }

  /* line plot: o = {x:[a,b], y:[a,b], xl, yl, s:[{p:[[x,y]...], c, w, dash, t}], v:[{x,t,c}], h:[...], dots:[{x,y,c,t}]} */
  function plot(p, o) {
    const { ctx: g, w, h } = p, L = 52, R = 12, T = 14, B = 38, col = (c) => css("--" + (c || "accent"));
    const X = (x) => L + (x - o.x[0]) / (o.x[1] - o.x[0]) * (w - L - R), Y = (y) => h - B - (y - o.y[0]) / (o.y[1] - o.y[0]) * (h - T - B);
    g.clearRect(0, 0, w, h); g.font = "12px system-ui"; g.lineWidth = 1; g.strokeStyle = css("--line"); g.fillStyle = css("--muted");
    const ticks = (a, b) => { const r = (b - a) / 4, m = Math.pow(10, Math.floor(Math.log10(r))), s = [1, 2, 2.5, 5, 10].map((k) => k * m).find((k) => k >= r * 0.8); const t = []; for (let k = Math.ceil(a / s - 1e-9); k * s <= b + 1e-9 * s; k++) t.push(k * s); return t; };
    ticks(...o.x).forEach((t) => { g.beginPath(); g.moveTo(X(t), T); g.lineTo(X(t), h - B); g.stroke(); g.textAlign = "center"; g.fillText(sig(+t.toPrecision(6)), X(t), h - B + 15); });
    ticks(...o.y).forEach((t) => { g.beginPath(); g.moveTo(L, Y(t)); g.lineTo(w - R, Y(t)); g.stroke(); g.textAlign = "right"; g.fillText(sig(+t.toPrecision(6)), L - 5, Y(t) + 4); });
    g.fillStyle = css("--ink"); g.textAlign = "center"; g.fillText(o.xl || "", (L + w - R) / 2, h - 6);
    g.save(); g.translate(12, (T + h - B) / 2); g.rotate(-PI / 2); g.fillText(o.yl || "", 0, 0); g.restore();
    g.save(); g.beginPath(); g.rect(L, T, w - L - R, h - T - B); g.clip();
    (o.area || []).forEach((a) => { g.fillStyle = col(a.c); g.globalAlpha = 0.14; g.beginPath(); a.p.forEach(([x, y], i) => (i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y)))); g.closePath(); g.fill(); g.globalAlpha = 1; });
    (o.v || []).forEach((q) => { g.strokeStyle = col(q.c || "muted"); g.setLineDash([4, 4]); g.beginPath(); g.moveTo(X(q.x), T); g.lineTo(X(q.x), h - B); g.stroke(); g.setLineDash([]); });
    (o.h || []).forEach((q) => { g.strokeStyle = col(q.c || "muted"); g.setLineDash([4, 4]); g.beginPath(); g.moveTo(L, Y(q.y)); g.lineTo(w - R, Y(q.y)); g.stroke(); g.setLineDash([]); });
    (o.s || []).forEach((s) => {
      g.strokeStyle = col(s.c); g.lineWidth = s.w || 2.4; g.setLineDash(s.dash ? [6, 5] : []); g.beginPath(); let pen = false;
      s.p.forEach(([x, y]) => { if (!isFinite(y)) { pen = false; return; } const yy = Math.max(-2000, Math.min(2000, Y(y))); pen ? g.lineTo(X(x), yy) : g.moveTo(X(x), yy); pen = true; }); g.stroke(); g.setLineDash([]); g.lineWidth = 1;
    });
    (o.dots || []).forEach((d) => { g.fillStyle = col(d.c || "bad"); g.beginPath(); g.arc(X(d.x), Y(d.y), d.r || 5, 0, 2 * PI); g.fill(); });
    g.restore();
    g.textAlign = "left"; g.font = "600 12px system-ui";
    (o.v || []).forEach((q) => { if (q.t) { const right = X(q.x) > w - 80; g.textAlign = right ? "right" : "left"; g.fillStyle = col(q.c || "muted"); g.fillText(q.t, X(q.x) + (right ? -4 : 4), T + 12 + (q.dy || 0)); } });
    let ky = T + 14; const keys = (o.s || []).filter((s) => s.t); const kx = o.key === "left" ? L + 8 : w - R - 8;
    if (o.key !== "none") keys.forEach((s) => { g.fillStyle = col(s.c); g.textAlign = o.key === "left" ? "left" : "right"; g.fillText(s.t, kx, ky + (o.ky || 0)); ky += 15; });
    (o.dots || []).forEach((d) => { if (d.t) { g.fillStyle = col(d.c || "bad"); const rt = d.left || X(d.x) > w - 90; g.textAlign = rt ? "right" : "left"; g.fillText(d.t, X(d.x) + (rt ? -8 : 8), Y(d.y) - 7); } });
    return { X, Y };
  }
  const fn = (f, a, b, n = 200) => linspace(a, b, n).map((x) => [x, f(x)]);


  /* ---- small complex helper ---- */
  const C = (re, im = 0) => ({ re, im }), add = (a, b) => C(a.re + b.re, a.im + b.im), sub = (a, b) => C(a.re - b.re, a.im - b.im), mul = (a, b) => C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re),
    inv = (a) => { const d = a.re * a.re + a.im * a.im || 1e-300; return C(a.re / d, -a.im / d); }, scl = (a, k) => C(a.re * k, a.im * k), csq = (a) => { const r = Math.hypot(a.re, a.im), p = Math.sqrt(Math.max(0, (r + a.re) / 2)), q = Math.sqrt(Math.max(0, (r - a.re) / 2)); return C(p, a.im < 0 ? -q : q); };
  const bethe = (z, D = 1) => { const s = mul(csq(C(z.re - D, z.im)), csq(C(z.re + D, z.im))); return scl(sub(z, s), 2 / (D * D)); };
  const lor = (x, g) => g / PI / (x * x + g * g), fermi = (e, T) => 1 / (Math.exp(Math.max(-500, Math.min(500, e / T))) + 1);

  /* ---- the main widget: from self-energy to spectrum ---- */
  W.spectral = (el) => {
    let kind = "fl";
    const f = frame(el, "Shape Σ, watch the spectrum", "A level or band state at energy ε. The self-energy shifts it, broadens it, or splits it.",
      [["e", "bare energy ε", -2, 2, 0.05, 0.3], ["g", "strength of Σ", 0, 3, 0.02, 0.8], ["d", "constant damping", 0.01, 0.4, 0.01, 0.03]], [[380, 270], [380, 270]], (v, [p, q]) => {
        const S = { fl: (w) => { const c = 1.2, g = v.g; return C(-g * w * c * c / (w * w + c * c), -g * w * w * c / (w * w + c * c)); },        // Fermi liquid: Im ~ -w² at small w
          mott: (w) => mul(C(v.g * v.g), inv(C(w, 0.03))), hf: () => C(v.g - 0.8), boson: (w) => { const O = 1; const a = inv(C(w - O - 0.2, 0.05)), b = inv(C(w + O + 0.2, 0.05)); return scl(add(a, b), v.g * v.g / 2); } }[kind];
        const s = (w) => { const x = S(w); return C(x.re, x.im - v.d); }, G = (w) => inv(sub(C(w - v.e), s(w))), xs = linspace(-4, 4, 1601), A = xs.map((w) => [w, -G(w).im / PI]);
        const tot = A.reduce((a, b) => a + b[1], 0) * (xs[1] - xs[0]), mx = Math.max(...A.map((a) => a[1]));
        plot(p, { x: [-4, 4], y: [-4, 4], xl: "ω", yl: "self-energy", key: "left", s: [{ p: xs.map((w) => [w, s(w).re]), t: "Re Σ" }, { p: xs.map((w) => [w, s(w).im]), c: "bad", t: "Im Σ" }, { p: [[-4, -4 - v.e], [4, 4 - v.e]], c: "muted", dash: 1, w: 1.3, t: "ω − ε" }] });
        plot(q, { x: [-4, 4], y: [0, Math.min(mx * 1.1, 12)], xl: "ω", yl: "spectral function A(ω)", s: [{ p: A, c: "warn" }], v: [{ x: v.e, t: "ε" }] });
        const Z = 1 / (1 - (S(0.01).re - S(-0.01).re) / 0.02);
        return { fl: `Fermi liquid: Z = <b>${fx(Z)}</b>. Damping vanishes as ω² near ω = 0, so the peak is sharp there. The missing weight 1 − Z sits in the broad background.`, mott: "A pole in Σ <b>splits</b> the level in two. This is how a Mott gap opens: Hubbard's atom has Σ = U²/4ω.", hf: "A constant real Σ only shifts the level. That's all Hartree–Fock can do.", boson: "Coupling to a boson of energy 1: satellites appear, and the main peak loses weight and moves." }[kind] + ` <span class="muted small">Peaks sit where the dashed line crosses Re Σ and Im Σ is small. Area in the window: ${fx(tot)}.</span>`;
      }, `<div class="w-row"><select><option value="fl">Fermi liquid</option><option value="hf">constant (Hartree–Fock)</option><option value="mott">one pole (Mott)</option><option value="boson">boson satellites</option></select></div>`);
    el.querySelector("select").onchange = (e) => { kind = e.target.value; f.go(); };
  };

  W.dimer = (el) => frame(el, "Two sites, solved exactly", "Hubbard dimer with two electrons: energies against U.", [["U", "U / t", 0, 14, 0.1, 4]], [[560, 280]], (v, [p]) => {
    const g = (U) => (U - Math.sqrt(U * U + 16)) / 2, docc = (U) => 0.25 * (1 - U / Math.sqrt(U * U + 16)) ;
    plot(p, { x: [0, 14], y: [-4.5, 14], xl: "U / t", yl: "energy / t", key: "left", s: [{ p: fn(g, 0, 14), t: "singlet ground state" }, { p: [[0, 0], [14, 0]], c: "warn", t: "triplet" }, { p: fn((U) => U, 0, 14), c: "muted", t: "singlet with a doubly occupied site" }, { p: fn((U) => (U + Math.sqrt(U * U + 16)) / 2, 0, 14), c: "bad", t: "highest singlet" }], dots: [{ x: v.U, y: g(v.U) }] });
    return `Ground state ${fx(g(v.U))} t. Double occupancy per site: <b>${fx(docc(v.U), 3)}</b> (0.25 without interaction). Singlet–triplet gap ${fx(-g(v.U))} t, close to 4t²/U = ${v.U ? fx(4 / v.U) : "∞"} t for large U.`;
  });

  W.chain = (el) => frame(el, "Green's function of a chain", "Local density of states of a tight-binding chain, with one impurity of strength V at the origin.", [["V", "impurity V / t", -4, 4, 0.05, 0], ["n", "broadening", 0.01, 0.3, 0.01, 0.03]], [[560, 270]], (v, [p]) => {
    const G0 = (w) => { const z = C(w, v.n), s = mul(csq(C(w - 2, v.n)), csq(C(w + 2, v.n))); return inv(s); }, G = (w) => { const g = G0(w); return mul(g, inv(sub(C(1), scl(g, v.V)))); };
    plot(p, { x: [-5, 5], y: [0, 1], xl: "energy / t", yl: "local density of states", s: [{ p: fn((w) => -G0(w).im / PI, -5, 5, 800), c: "muted", dash: 1, t: "no impurity" }, { p: fn((w) => -G(w).im / PI, -5, 5, 800), t: "at the impurity" }], v: v.V ? [{ x: Math.sign(v.V) * Math.sqrt(4 + v.V * v.V), t: "bound state", c: "bad" }] : [] });
    return v.V ? `Any V binds a state in one dimension, at E = ${fx(Math.sign(v.V) * Math.sqrt(4 + v.V * v.V))} t, outside the band.` : "The band edges carry the square-root peaks of one dimension.";
  });

  W.matsu = (el) => frame(el, "Poles and Matsubara frequencies", "The complex plane: fermionic frequencies on the imaginary axis (dots) and a pole at energy ε.", [["T", "temperature", 0.05, 1, 0.01, 0.3], ["e", "energy ε", -2, 2, 0.05, 0.7], ["N", "terms in the sum", 1, 200, 1, 10, (v) => fx(v, 0)]], [[330, 280], [380, 280]], (v, [p, q]) => {
    const d = []; for (let n = -20; n < 20; n++) { const w = (2 * n + 1) * PI * v.T; if (Math.abs(w) < 4) d.push({ x: 0, y: w, r: 3, c: "accent" }); }
    plot(p, { x: [-3, 3], y: [-4, 4], xl: "Re z", yl: "Im z", h: [{ y: 0 }], dots: [...d, { x: v.e, y: 0, t: "pole" }] });
    const S = (N, tail) => { let s = 0; for (let n = 0; n < N; n++) { const w = (2 * n + 1) * PI * v.T; s += -2 * v.T * v.e / (w * w + v.e * v.e); } if (tail) s += -v.e / (PI * PI * v.T * 2 * N) ; return s + 0.5; }, ex = fermi(v.e, v.T);
    plot(q, { x: [1, 200], y: [Math.min(ex, 0.5) - 0.05, Math.max(ex, 0.5) + 0.05], xl: "terms", yl: "occupation from the sum", s: [{ p: linspace(1, 200, 200).map((N) => [N, S(Math.round(N))]), t: "plain sum" }, { p: linspace(1, 200, 200).map((N) => [N, S(Math.round(N), 1)]), c: "good", t: "with tail" }], h: [{ y: ex, c: "bad" }], dots: [{ x: v.N, y: S(v.N) }] });
    return `Exact occupation ${fx(ex, 4)}, plain sum ${fx(S(v.N), 4)}, with the tail added ${fx(S(v.N, 1), 4)}. Handling the 1/iω tail exactly is the first rule of Matsubara numerics.`;
  });

  W.lead = (el) => frame(el, "A level coupled to a lead", "The lead enters only through its self-energy Δ(ω) = V² g(ω). This one is exact.", [["e", "level energy", -2, 2, 0.05, 0.3], ["V", "coupling V", 0.02, 1.2, 0.01, 0.3]], [[380, 270], [380, 270]], (v, [p, q]) => {
    const D = (w) => scl(bethe(C(w, 1e-3)), v.V * v.V), G = (w) => inv(sub(C(w - v.e, 1e-3), D(w)));
    plot(p, { x: [-3, 3], y: [-3, 3], xl: "energy / half bandwidth", yl: "embedding self-energy", s: [{ p: fn((w) => D(w).re, -3, 3, 600), t: "Re Δ" }, { p: fn((w) => D(w).im, -3, 3, 600), c: "bad", t: "Im Δ" }] });
    plot(q, { x: [-3, 3], y: [0, 3], xl: "energy / half bandwidth", yl: "density of states on the level", s: [{ p: fn((w) => -G(w).im / PI, -3, 3, 1200), c: "warn" }], v: [{ x: v.e, t: "ε" }] });
    return `Width inside the band: Γ = 2π V² ρ ≈ <b>${fx(-2 * D(Math.max(-0.99, Math.min(0.99, v.e))).im)}</b>. ${v.V > 0.75 ? "With strong coupling the level splits into states outside the band." : Math.abs(v.e) > 1 ? "Outside the band there is no decay: the level stays sharp, only shifted." : "Inside the band an electron leaks into the lead."}`;
  });

  W.disorder = (el) => frame(el, "A random alloy", "Two kinds of atoms at ±W/2 on the Bethe lattice. Compare the approximations for the density of states.", [["W", "energy difference W", 0, 3, 0.02, 0.8], ["c", "concentration", 0.05, 0.95, 0.01, 0.5]], [[560, 290]], (v, [p]) => {
    const ea = v.W / 2, eb = -v.W / 2, c = v.c, mean = c * ea + (1 - c) * eb, vr = c * (1 - c) * v.W * v.W, xs = linspace(-2.5, 2.5, 241), T = [[], [], []];
    xs.forEach((w) => { const z = C(w, 0.01); let s = C(mean, -0.3), b = C(mean, -0.3); for (let i = 0; i < 160; i++) { const g = bethe(sub(z, s)), i0 = add(inv(g), s), ga = inv(C(i0.re - ea, i0.im)), gb = inv(C(i0.re - eb, i0.im)), av = add(scl(ga, c), scl(gb, 1 - c)), n = sub(i0, inv(av)); s = add(scl(s, 0.5), scl(n, 0.5)); const h = bethe(sub(z, b)); b = add(scl(b, 0.5), scl(add(C(mean), scl(h, vr)), 0.5)); } T[0].push([w, -bethe(C(w - mean, 0.01)).im / PI]); T[1].push([w, -bethe(sub(z, b)).im / PI]); T[2].push([w, -bethe(sub(z, s)).im / PI]); });
    plot(p, { x: [-2.5, 2.5], y: [0, 1], xl: "energy / half bandwidth", yl: "density of states", s: [{ p: T[0], c: "muted", dash: 1, t: "average crystal" }, { p: T[1], t: "self-consistent Born" }, { p: T[2], c: "warn", t: "CPA" }] });
    return v.W > 1.1 ? "Strong disorder: the band splits into two. CPA sees the split, the Born approximation knows only the variance and doesn't." : "Weak disorder: all three agree roughly, and Born is enough.";
  });

  W.exchange = (el) => frame(el, "Hartree–Fock for the electron gas", "Exchange self-energy and energy band of the uniform electron gas.", [["r", "density parameter r_s", 1, 8, 0.1, 4]], [[560, 290]], (v, [p]) => {
    const kF = 1.9192 / v.r, L = (x) => (Math.abs(x - 1) < 1e-6 ? 0.5 : x < 1e-6 ? 1 : 0.5 + (1 - x * x) / (4 * x) * Math.log(Math.abs((1 + x) / (1 - x)))), E = kF * kF / 2, S = (x) => -2 * kF / PI * L(x), Ha = 27.211;
    plot(p, { x: [0, 2], y: [-25, 30], xl: "k / kF", yl: "energy (eV)", key: "left", s: [{ p: fn((x) => E * x * x * Ha, 0, 2), c: "muted", dash: 1, t: "free electrons" }, { p: fn((x) => S(x) * Ha, 0, 2, 400), t: "exchange self-energy" }, { p: fn((x) => (E * x * x + S(x)) * Ha, 0, 2, 400), c: "warn", t: "Hartree–Fock band" }], v: [{ x: 1, t: "kF", c: "bad" }] });
    return `Band width: free ${fx(E * Ha, 1)} eV, Hartree–Fock ${fx((E + S(1) - S(0)) * Ha, 1)} eV. Experiments on sodium (r_s ≈ 4) find about 2.7 eV, <b>narrower</b> than free. The slope at kF is infinite: this is the failure that screening repairs.`;
  });

  W.phase = (el) => frame(el, "Why Im Σ goes as ω²", "Count the ways in which an electron at energy ω above the Fermi level can decay into an electron and a particle–hole pair.", [["w", "energy ω of the electron", 0.05, 1, 0.01, 0.5], ["T", "temperature", 0, 0.3, 0.005, 0]], [[330, 270], [380, 270]], (v, [p, q]) => {
    const g = p.ctx; g.clearRect(0, 0, 330, 270); const X = (x) => 40 + x * 250, Y = (y) => 235 - y * 200;
    g.strokeStyle = css("--line"); g.strokeRect(X(0), Y(1), 250, 200); g.fillStyle = css("--accent"); g.globalAlpha = 0.25; g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(v.w), Y(0)); g.lineTo(X(0), Y(v.w)); g.closePath(); g.fill(); g.globalAlpha = 1; g.strokeStyle = css("--accent"); g.lineWidth = 2; g.stroke(); g.lineWidth = 1;
    g.fillStyle = css("--ink"); g.font = "12px system-ui"; g.textAlign = "center"; g.fillText("energy of electron 1", 165, 258); g.save(); g.translate(16, 135); g.rotate(-PI / 2); g.fillText("energy of electron 2", 0, 0); g.restore(); g.fillText("allowed final states", X(v.w * 0.33), Y(v.w * 0.33));
    const I = (w) => (w * w + PI * PI * v.T * v.T) / 2;
    plot(q, { x: [-1, 1], y: [0, 1], xl: "ω", yl: "decay rate (scaled)", s: [{ p: fn(I, -1, 1), c: "bad" }], dots: [{ x: v.w, y: I(v.w) }] });
    return `The hole's energy is fixed by the other two, so the phase space is the triangle: area ω²/2 = ${fx(v.w * v.w / 2, 3)}. With temperature: ω² + (πT)². Pauli's principle makes electrons near the Fermi level long-lived, however strong the interaction.`;
  });

  W.lindhard = (el) => frame(el, "Static screening in one, two and three dimensions", "The Lindhard function: how strongly the electron gas answers a static ripple with wave number q.", [["q", "q / 2kF", 0.02, 2, 0.01, 1]], [[560, 280]], (v, [p]) => {
    const f3 = (x) => (Math.abs(x - 1) < 1e-6 ? 0.5 : 0.5 + (1 - x * x) / (4 * x) * Math.log(Math.abs((1 + x) / (1 - x)))), f2 = (x) => (x <= 1 ? 1 : 1 - Math.sqrt(1 - 1 / (x * x))), f1 = (x) => Math.log(Math.abs((1 + x) / (1 - x))) / (2 * x);
    plot(p, { x: [0, 2], y: [0, 2.5], xl: "q / 2kF", yl: "response / density of states", s: [{ p: fn(f1, 0.01, 2, 800), c: "bad", t: "1D" }, { p: fn(f2, 0.01, 2, 800), c: "warn", t: "2D" }, { p: fn(f3, 0.01, 2, 800), t: "3D" }], v: [{ x: v.q }] });
    return `At q = 2kF the response is singular: a logarithmic divergence in 1D (Peierls instability), a kink in 2D, and an infinite slope in 3D. Values at your q: ${isFinite(f1(v.q)) ? fx(f1(v.q)) : "∞"}, ${fx(f2(v.q))}, ${fx(f3(v.q))}.`;
  });

  W.plasmon = (el) => frame(el, "Excitations of the electron gas", "Where the energy goes: the particle–hole region and the plasmon (RPA, 3D).", [["r", "r_s", 1, 8, 0.1, 4]], [[560, 300]], (v, [p]) => {
    const kF = 1.9192 / v.r, EF = kF * kF / 2, wp = Math.sqrt(3 / v.r ** 3) / EF; // in EF
    const up = (x) => x * x + 2 * x, lo = (x) => Math.max(0, x * x - 2 * x), eps = (x, w) => { const F = (y) => (Math.abs(1 - y * y) < 1e-9 ? 0 : (1 - y * y) * Math.log(Math.abs((1 + y) / (1 - y)))), a = w / (2 * x) - x / 2, b = w / (2 * x) + x / 2; const chi = 0.5 + (F(b) - F(a)) / (4 * x) ; return 1 + 4 / (PI * kF * x * x) * chi; };
    const pl = []; for (let x = 0.03; x < 1.6; x += 0.02) { let a = up(x) + 1e-4, b = 12, fa = eps(x, a), fb = eps(x, b); if (fa * fb > 0) break; for (let i = 0; i < 50; i++) { const c = (a + b) / 2, fc = eps(x, c); fa * fc <= 0 ? (b = c) : ((a = c), (fa = fc)); } pl.push([x, (a + b) / 2]); }
    plot(p, { x: [0, 2.5], y: [0, 7], xl: "q / kF", yl: "ω / EF", key: "left", area: [{ p: [...fn(up, 0, 2.5), ...fn(lo, 0, 2.5).reverse()] }], s: [{ p: fn(up, 0, 2.5), w: 1.4, t: "particle–hole pairs (shaded)" }, { p: fn(lo, 2, 2.5), w: 1.4 }, { p: pl, c: "bad", t: "plasmon" }] });
    return `Plasmon energy at q = 0: <b>${fx(wp)} EF = ${fx(wp * EF * 27.211, 1)} eV</b>. Where the plasmon meets the shaded region it decays into electron–hole pairs (Landau damping).`;
  });

  W.gw = (el) => frame(el, "GW in one picture", "A state coupled to a plasmon of energy ω_p: quasiparticle and satellite. GW against the cumulant (exact for a core level).", [["g", "coupling g = a (mean number of plasmons)", 0.02, 1.5, 0.01, 0.6], ["d", "broadening", 0.03, 0.3, 0.01, 0.08]], [[560, 290]], (v, [p]) => {
    // core level at 0, occupied: Sigma = a wp²/(w + wp - i...) , relaxation shift a wp
    const a = v.g, S = (w) => mul(C(a), inv(C(w + 1, v.d))), G = (w) => inv(sub(C(w, v.d), S(w))), ex = (w) => { let s = 0, f = Math.exp(-a); for (let n = 0; n < 12; n++) { s += f * lor(w - a + n, v.d); f *= a / (n + 1); } return s; };
    plot(p, { x: [-5, 2], y: [0, Math.max(1.5, ex(a) * 1.1)], xl: "energy / ω_p", yl: "spectral function", key: "left", s: [{ p: fn((w) => -G(w).im / PI, -5, 2, 900), t: "GW (one Dyson equation)" }, { p: fn(ex, -5, 2, 900), c: "warn", t: "cumulant = exact" }] });
    return `Exact: peaks at distance ω_p with Poisson weights, main peak e<sup>−a</sup> = ${fx(Math.exp(-a))}. GW gives only <b>one</b> satellite, too far away (at ${fx((-1 - Math.sqrt(1 + 4 * a)) / 2 - (-1 + Math.sqrt(1 + 4 * a)) / 2)} ω_p from the main peak instead of −1).`;
  });

  W.ladder = (el) => frame(el, "Summing a ladder", "Repeated scattering of two particles by a contact interaction U: the T-matrix T = U/(1 − U Π) in 1D, 2D-like and 3D-like cases.", [["U", "U / half bandwidth", -4, 4, 0.05, -1.5]], [[560, 280]], (v, [p]) => {
    const g = (w) => bethe(C(w, 0.02)), T = (w) => mul(C(v.U), inv(sub(C(1), scl(g(w), v.U)))), xs = linspace(-3, 3, 900);
    plot(p, { x: [-3, 3], y: [-8, 8], xl: "pair energy / half bandwidth", yl: "T-matrix", s: [{ p: xs.map((w) => [w, T(w).re]), t: "Re T" }, { p: xs.map((w) => [w, T(w).im]), c: "bad", t: "Im T" }], h: [{ y: v.U, c: "muted" }] });
    const c = Math.abs(v.U) > 0.5; return c ? `|U| is above the threshold (here ½): T has a pole at E = <b>${fx(v.U + 0.25 / v.U)}</b>, a ${v.U < 0 ? "bound pair" : "repulsively bound (anti-bound) pair"}. No finite order in U can produce it.` : "Weak interaction: T differs little from U (dashed line).";
  });

  W.stoner = (el) => frame(el, "Close to magnetism", "Exchange-enhanced spin response χ = χ₀/(1 − Uχ₀) and the damping it gives to electrons.", [["I", "Stoner product U N(0)", 0, 0.99, 0.01, 0.8]], [[380, 270], [380, 270]], (v, [p, q]) => {
    const im = (w) => { const a = 1 - v.I, x = w * 1.2; return x / (a * a + (v.I * x) ** 2); };
    plot(p, { x: [0, 1.5], y: [0, 6], xl: "energy / bandwidth scale", yl: "Im χ (spin fluctuations)", s: [{ p: fn((w) => w * 1.2, 0, 1.5), c: "muted", dash: 1, t: "bare" }, { p: fn(im, 0, 1.5, 400), c: "warn", t: "enhanced" }] });
    const S = (w) => { let s = 0; for (let k = 0; k < 60; k++) s += im(w * (k + 0.5) / 60) * w / 60; return v.I * v.I * s; };
    plot(q, { x: [0, 1.5], y: [0, 3], xl: "ω", yl: "−Im Σ (scaled)", s: [{ p: fn(S, 0.001, 1.5, 150), c: "bad" }] });
    return `Static enhancement: <b>${fx(1 / (1 - v.I), 1)}</b> times. The fluctuations become slow (energy scale ∝ 1 − UN(0)) and strong, and electrons scatter from them. At the critical point −Im Σ no longer starts as ω².`;
  });

  W.kink = (el) => frame(el, "The kink from phonons", "Band dispersion near the Fermi level with coupling to an Einstein phonon (Migdal, T = 0).", [["l", "coupling λ", 0, 2, 0.02, 0.8], ["O", "phonon energy", 20, 100, 1, 60, (v) => v + " meV"]], [[380, 280], [380, 280]], (v, [p, q]) => {
    const O = v.O, re = (w) => -v.l * O / 2 * Math.log(Math.abs((w + O + 0.5) / (w - O - 0.5 * 0 - 0.4999))) * 1, im = (w) => (Math.abs(w) > O ? -v.l * PI * O / 2 : 0);
    plot(p, { x: [-200, 0], y: [-200, 0], xl: "bare band energy (meV)", yl: "energy (meV)", key: "left", s: [{ p: [[-200, -200], [0, 0]], c: "muted", dash: 1, t: "bare" }, { p: linspace(-199, 0, 600).filter((w) => Math.abs(Math.abs(w) - O) > 1).map((w) => [w - re(w), w]), c: "warn", t: "measured dispersion" }], h: [{ y: -O, c: "bad" }] });
    plot(q, { x: [-200, 200], y: [-250, 150], xl: "ω (meV)", yl: "self-energy (meV)", s: [{ p: fn(re, -200, 200, 700), t: "Re Σ" }, { p: fn(im, -200, 200, 700), c: "bad", t: "Im Σ" }] });
    return `Below the phonon energy electrons are heavier by 1 + λ = <b>${fx(1 + v.l)}</b>, and undamped. Above it they can emit a phonon: Im Σ jumps to −πλΩ/2 = ${fx(-PI * v.l * O / 2, 0)} meV and the slope returns to the bare one.`;
  });

  W.polaron = (el) => frame(el, "One electron and one oscillator", "The exactly solvable level with phonons (Lang–Firsov) against second-order theory and the self-consistent rainbow sum.", [["g", "Huang–Rhys factor S = (g/Ω)²", 0.02, 4, 0.02, 0.8], ["d", "broadening / Ω", 0.03, 0.3, 0.01, 0.07]], [[560, 290]], (v, [p]) => {
    const S = v.g, ex = (w) => { let s = 0, f = Math.exp(-S); for (let n = 0; n < 25; n++) { s += f * lor(w + S - n, v.d); f *= S / (n + 1); } return s; }, G2 = (w) => inv(sub(C(w, v.d), mul(C(S), inv(C(w - 1, v.d))))), GR = (w) => { let x = C(0); for (let n = 30; n >= 1; n--) x = mul(C(S), inv(sub(C(w - n, v.d), x))); return inv(sub(C(w, v.d), x)); };
    plot(p, { x: [-5, 7], y: [0, Math.max(1.2, 4.6 * 0.07 / v.d * Math.max(0.25, Math.exp(-S)) * 1.15)], xl: "energy / Ω", yl: "spectral function", s: [{ p: fn(ex, -5, 7, 1200), c: "warn", t: "exact" }, { p: fn((w) => -G2(w).im / PI, -5, 7, 1200), dash: 1, t: "second order" }, { p: fn((w) => -GR(w).im / PI, -5, 7, 1200), c: "bad", w: 1.6, t: "rainbow diagrams" }] });
    return `Exact ground state at −S Ω = <b>${fx(-S)} Ω</b> with weight e<sup>−S</sup> = ${fx(Math.exp(-S))}. The rainbow sum (no crossed lines) gets the energy too high at strong coupling: crossing diagrams, the vertex corrections, matter here.`;
  });

  W.nambu = (el) => frame(el, "Off-diagonal self-energy", "In a superconductor the self-energy is a 2 × 2 matrix. Its off-diagonal part mixes electrons and holes.", [["d", "gap Δ", 0, 1, 0.01, 0.4], ["G", "pair breaking / broadening", 0.01, 0.3, 0.01, 0.04], ["x", "band energy ξ", -2, 2, 0.02, -0.5]], [[380, 280], [380, 280]], (v, [p, q]) => {
    const E = (x) => Math.hypot(x, v.d);
    plot(p, { x: [-2, 2], y: [-2.2, 2.2], xl: "band energy ξ", yl: "excitation energy", s: [{ p: fn(E, -2, 2), t: "+E" }, { p: fn((x) => -E(x), -2, 2), c: "warn", t: "−E" }, { p: [[-2, -2], [2, 2]], c: "muted", dash: 1, w: 1.3 }], v: [{ x: v.x }] });
    const e = E(v.x), u = (1 + v.x / e) / 2;
    plot(q, { x: [-2.5, 2.5], y: [0, 4], xl: "ω", yl: "spectral function", s: [{ p: fn((w) => u * lor(w - e, v.G) + (1 - u) * lor(w + e, v.G), -2.5, 2.5, 900), c: "bad" }] });
    return `Two peaks at ±${fx(e)} with weights u² = ${fx(u)} and v² = ${fx(1 - u)}. In the language of module 6 the normal self-energy is Σ = Δ²/(ω + ξ): a pole that sits exactly at the Fermi surface.`;
  });

  W.luttinger = (el) => frame(el, "Counting electrons", "Momentum distribution of an interacting Fermi liquid. The jump is Z, its position doesn't move.", [["Z", "quasiparticle weight Z", 0.02, 1, 0.01, 0.6]], [[560, 270]], (v, [p]) => {
    const n = (k) => { const s = (1 - v.Z) / 2; return k < 1 ? 1 - s * (0.35 + 0.65 * Math.pow(k, 6)) * 1 : s * Math.exp(-(k - 1) * 3.2); };
    plot(p, { x: [0, 2], y: [0, 1.1], xl: "k / kF", yl: "occupation n(k)", s: [{ p: [[0, 1], [1, 1], [1, 0], [2, 0]], c: "muted", dash: 1, t: "free electrons" }, { p: fn(n, 0, 2, 600), t: "interacting (sketch)" }], v: [{ x: 1, t: "kF", c: "bad" }] });
    return `Jump at kF: <b>Z = ${fx(v.Z)}</b>, mass factor at least 1/Z = ${fx(1 / v.Z, 1)} if Σ depends only on ω. Luttinger's theorem: the volume inside kF is fixed by the density, whatever the interaction, as long as Σ behaves.`;
  });

  W.atom = (el) => frame(el, "The Hubbard atom", "A single site with repulsion U: spectrum and self-energy at any filling.", [["U", "U", 0, 6, 0.05, 3], ["m", "chemical potential / U", -0.5, 1.5, 0.01, 0.5], ["T", "temperature", 0.02, 1, 0.01, 0.1]], [[380, 270], [380, 270]], (v, [p, q]) => {
    const mu = v.m * v.U, b = 1 / v.T, x = Math.exp(Math.min(300, b * mu)), y = Math.exp(Math.min(600, b * (2 * mu - v.U))), Zp = 1 + 2 * x + y, n = Math.min(1, (x + y) / Zp) || 0.5, d = 0.05;
    plot(p, { x: [-6, 6], y: [0, 4], xl: "ω (from the chemical potential)", yl: "spectral function", s: [{ p: fn((w) => (1 - n) * lor(w + mu, d) + n * lor(w + mu - v.U, d), -6, 6, 1200), c: "warn" }], v: [{ x: 0, t: "μ" }] });
    const S = (w) => { const z = C(w + mu - v.U * (1 - n), d); return add(C(v.U * n), mul(C(v.U * v.U * n * (1 - n)), inv(z))); };
    plot(q, { x: [-6, 6], y: [-12, 12], xl: "ω", yl: "self-energy", s: [{ p: fn((w) => S(w).re, -6, 6, 1200), t: "Re Σ" }, { p: fn((w) => S(w).im, -6, 6, 1200), c: "bad", t: "Im Σ" }] });
    return `Occupation per spin n = <b>${fx(n)}</b>. Exact: Σ = Un + U²n(1−n)/(ω + μ − U(1−n)). The pole between the two peaks is the root of the Mott insulator.`;
  });

  W.kondo = (el) => frame(el, "Asymptotic freedom in a metal", "Poor man's scaling: the coupling between an impurity spin and the electrons grows when the energy scale is lowered.", [["J", "bare coupling N(0)J", 0.05, 0.4, 0.005, 0.15], ["D", "bandwidth", 0.5, 10, 0.1, 5, (v) => fx(v, 1) + " eV"]], [[560, 280]], (v, [p]) => {
    const TK = v.D * 11604.5 * Math.exp(-1 / v.J), g = (lt) => { const x = 1 / v.J - Math.log(v.D * 11604.5 / 10 ** lt); return x > 0.12 ? 1 / x : NaN; }, l = Math.log10(TK), a = Math.min(l - 0.5, 0), b = Math.log10(v.D * 11604.5);
    plot(p, { x: [a, b], y: [0, 3], xl: "log₁₀ (energy scale in K)", yl: "running coupling", s: [{ p: fn(g, a, b, 500) }], v: [{ x: l, t: "T_K", c: "bad" }] });
    return `Kondo temperature T_K ≈ D e<sup>−1/N(0)J</sup> = <b>${sig(TK)} K</b>. Below it perturbation theory breaks down, and the spin is screened into a singlet. An antiferromagnetic J, however small, always gets there.`;
  });

  W.dmft = (el) => {
    const DATA = window.MB_DMFT || null;
    frame(el, "The Mott transition in DMFT", "Local spectral function of the half-filled Hubbard model on the Bethe lattice (computed with the project of this module, half bandwidth 1).", [["i", "interaction U", 0, DATA ? DATA.U.length - 1 : 1, 1, 3, (v) => (DATA ? "U = " + DATA.U[v] : "–")]], [[560, 300]], (v, [p]) => {
      if (!DATA) return "Data not loaded.";
      const A = DATA.A[v.i], w = DATA.w;
      plot(p, { x: [-4, 4], y: [0, 0.75], xl: "ω / half bandwidth", yl: "spectral function", s: [{ p: w.map((x) => [x, Math.abs(x) < 1 ? 2 / PI * Math.sqrt(1 - x * x) : 0]), c: "muted", dash: 1, w: 1.3, t: "U = 0" }, { p: w.map((x, i) => [x, A[i]]), c: "warn", t: "DMFT" }] });
      const Z = DATA.Z[v.i]; return Z > 0.02 ? `Quasiparticle weight Z = <b>${fx(Z)}</b>. A narrow peak at the Fermi level stands between two Hubbard bands.` : "<b class='w-bad'>Mott insulator</b>: the central peak is gone, and only the Hubbard bands remain. No symmetry is broken.";
    });
  };

  W.hubbardI = (el) => frame(el, "Hubbard's first approximation", "Atomic self-energy put into a band: two Hubbard bands.", [["U", "U / half bandwidth", 0, 4, 0.02, 1.5], ["n", "occupation per spin", 0.05, 0.95, 0.01, 0.5]], [[560, 280]], (v, [p]) => {
    const A = (w) => { const z = C(w, 0.01), a = inv(add(scl(inv(C(w - v.U, 0.01)), v.n), scl(inv(z), 1 - v.n))); return -bethe(a).im / PI; };
    plot(p, { x: [-2, 5.5], y: [0, 0.8], xl: "ω / half bandwidth", yl: "density of states", s: [{ p: fn(A, -2, 5.5, 1500), c: "warn" }] });
    return `Lower band weight 1 − n = ${fx(1 - v.n)}, upper band weight n = ${fx(v.n)} per spin. The gap appears for any U > 0. That's right for large U but wrong for small U, where the true system is a metal.`;
  });

  W.oned = (el) => frame(el, "No quasiparticles in one dimension", "Tunnelling density of states near the Fermi level of a Luttinger liquid with parameter K.", [["K", "Luttinger parameter K", 0.15, 1, 0.01, 0.4]], [[560, 270]], (v, [p]) => {
    const a = (v.K + 1 / v.K - 2) / 2;
    plot(p, { x: [-1, 1], y: [0, 1.3], xl: "energy (scaled)", yl: "density of states", s: [{ p: fn((w) => Math.pow(Math.abs(w), a), -1, 1, 801), c: "bad", t: "Luttinger liquid" }, { p: [[-1, 1], [1, 1]], c: "muted", dash: 1, t: "Fermi liquid" }] });
    return `Exponent γ = (K + 1/K − 2)/2 = <b>${fx(a)}</b> (spinless, bulk). An added electron breaks up into waves of density, so nothing enters at zero energy: Z = 0. Carbon nanotubes show such power laws.`;
  });

  W.drude = (el) => frame(el, "Conductivity from a self-energy", "Bubble conductivity with a frequency-dependent scattering rate.", [["g", "impurity scattering", 0.01, 0.5, 0.01, 0.05], ["l", "electron–boson coupling λ", 0, 2, 0.05, 0.8], ["O", "boson energy", 0.1, 1, 0.01, 0.4]], [[560, 280]], (v, [p]) => {
    const s = (w) => { let r = C(0); const N = 120; for (let k = 0; k < N; k++) { const e = -w * (k + 0.5) / N, S = (x) => C(-v.l * v.O / 2 * Math.log(Math.abs((x + v.O) / (x - v.O)) + 1e-9), -(Math.abs(x) > v.O ? PI * v.l * v.O / 2 : 0) - v.g / 2), a = S(e + w), b = S(e); r = add(r, inv(C(w - a.re + b.re, -a.im - b.im))); } return scl(mul(C(0, 1), r), 1 / N); };
    plot(p, { x: [0, 2], y: [0, Math.min(25, 1.1 / v.g)], xl: "ω", yl: "Re σ (scaled)", s: [{ p: fn((w) => v.g / (w * w + v.g * v.g), 0.002, 2, 400), c: "muted", dash: 1, t: "Drude" }, { p: fn((w) => s(w).re, 0.004, 2, 400), c: "warn", t: "with the self-energy" }] });
    return `The Drude peak narrows (heavier carriers, factor 1 + λ = ${fx(1 + v.l)}), and a new band starts at the boson energy, where light can create a boson together with an electron–hole pair (Holstein).`;
  });

  W.keldysh = (el) => frame(el, "Occupation out of equilibrium", "A level between two leads at different voltages: spectral function A and occupied part G<.", [["V", "voltage", 0, 4, 0.05, 2], ["e", "level energy", -2, 2, 0.05, 0.3], ["a", "asymmetry of the coupling (left share)", 0, 1, 0.01, 0.5], ["T", "temperature", 0.01, 0.5, 0.01, 0.05]], [[560, 290]], (v, [p]) => {
    const G = 0.5, A = (w) => lor(w - v.e, G / 2), F = (w) => v.a * fermi(w - v.V / 2, v.T) + (1 - v.a) * fermi(w + v.V / 2, v.T); let n = 0; linspace(-12, 12, 2401).forEach((w) => { n += A(w) * F(w) * 0.01; });
    plot(p, { x: [-4, 4], y: [0, 1.4], xl: "energy", yl: "spectral function", area: [{ p: [[-4, 0], ...fn((w) => A(w) * F(w), -4, 4, 300), [4, 0]], c: "accent" }], s: [{ p: fn(A, -4, 4, 400), c: "muted", dash: 1, t: "all states" }, { p: fn((w) => A(w) * F(w), -4, 4, 400), t: "occupied" }, { p: fn((w) => F(w), -4, 4, 400), c: "warn", w: 1.5, t: "distribution" }] });
    return `Occupation n = <b>${fx(n)}</b>. The distribution has two steps, one from each lead. No temperature or chemical potential can describe it: you need G<, and with it Σ<.`;
  });

  W.blockade = (el) => frame(el, "Coulomb diamonds", "Differential conductance of a quantum dot against gate and bias (rate equations, one level with charging energy U).", [["T", "temperature / U", 0.01, 0.15, 0.005, 0.03], ["a", "asymmetry", 0.1, 0.9, 0.05, 0.5]], [[560, 330, 1]], (v, [p]) => {
    const g = p.ctx, U = 1, cur = (e, V) => { const f = (x) => { const L = fermi(x - V / 2, v.T), R = fermi(x + V / 2, v.T); return [L, R]; }, a = v.a, [l1, r1] = f(e), [l2, r2] = f(e + U), w01 = 2 * (a * l1 + (1 - a) * r1), w10 = a * (1 - l1) + (1 - a) * (1 - r1), w12 = a * l2 + (1 - a) * r2, w21 = 2 * (a * (1 - l2) + (1 - a) * (1 - r2)), x1 = w01 / (w10 || 1e-12), x2 = x1 * w12 / (w21 || 1e-12), Z = 1 + x1 + x2, p0 = 1 / Z, p1 = x1 / Z, p2 = x2 / Z; return a * (2 * l1 * p0 - (1 - l1) * p1 + l2 * p1 - 2 * (1 - l2) * p2); };
    g.clearRect(0, 0, 560, 330); const ac = css("--accent"), rgb = [1, 3, 5].map((i) => parseInt(ac.slice(i, i + 2), 16));
    for (let i = 0; i < 125; i++) for (let j = 0; j < 72; j++) { const e = 0.8 - 2.6 * i / 124, V = -2.2 + 4.4 * j / 71, d = Math.max(0, (cur(e, V + 0.02) - cur(e, V - 0.02)) / 0.04), o = Math.min(1, d * v.T * 14 + d * 0.15); g.fillStyle = `rgba(${rgb},${o})`; g.fillRect(50 + i * 4, 10 + (71 - j) * 4, 4, 4); }
    g.strokeStyle = css("--line"); g.strokeRect(50, 10, 500, 288); g.fillStyle = css("--ink"); g.font = "12px system-ui"; g.textAlign = "center"; g.fillText("gate voltage →", 300, 320); g.save(); g.translate(20, 155); g.rotate(-PI / 2); g.fillText("bias voltage", 0, 0); g.restore(); g.font = "600 14px system-ui"; ["0", "1", "2"].forEach((t, k) => g.fillText(t, [90, 300, 505][k], 158));
    return "White diamonds: the number of electrons (0, 1, 2) is fixed and no current flows. A mean-field self-energy can't show them: they come from the pole of the atomic Σ.";
  });

  W.kb = (el) => frame(el, "Memory in real time", "Occupation of a level that is suddenly connected to a bath. A Markov (rate) equation against the exact answer with memory.", [["g", "coupling", 0.1, 2, 0.02, 0.8], ["W", "bandwidth of the bath", 0.3, 10, 0.1, 1.5]], [[560, 280]], (v, [p]) => {
    // Lorentzian bath: amplitude a'' + W a' + g W/2 a = 0
    const W0 = v.W, d2 = W0 * W0 / 4 - v.g * W0 / 2, a = (t) => { if (d2 > 0) { const s = Math.sqrt(d2); return Math.exp(-W0 * t / 2) * (Math.cosh(s * t) + W0 / 2 / s * Math.sinh(s * t)); } const s = Math.sqrt(-d2) || 1e-9; return Math.exp(-W0 * t / 2) * (Math.cos(s * t) + W0 / 2 / s * Math.sin(s * t)); };
    plot(p, { x: [0, 8], y: [0, 1.05], xl: "time", yl: "occupation", s: [{ p: fn((t) => Math.exp(-v.g * t), 0, 8), c: "muted", dash: 1, t: "rate equation" }, { p: fn((t) => a(t) ** 2, 0, 8, 400), t: "exact, with memory" }] });
    return d2 < 0 ? "Narrow bath: the electron comes back several times. A self-energy with memory is essential." : "Wide bath: the memory is short, and the golden rule works except at the very start, where the true decay begins as t².";
  });

  W.hs = (el) => frame(el, "Decoupling an interaction", "Effective action for the magnetisation field of one Hubbard site after the Hubbard–Stratonovich step.", [["U", "U / T", 0, 10, 0.05, 6]], [[560, 270]], (v, [p]) => {
    const S = (m) => v.U * m * m / 4 - Math.log(Math.cosh(v.U * m / 2)), xs = linspace(-1.6, 1.6, 400), y = xs.map(S), lo = Math.min(...y);
    plot(p, { x: [-1.6, 1.6], y: [lo - 0.2, lo + 2.5], xl: "field m", yl: "effective action", s: [{ p: xs.map((m, i) => [m, y[i]]) }] });
    return v.U > 2 ? "Two valleys: a local moment. The saddle point is mean-field theory, and hopping between the valleys (instantons in time) is what mean field misses." : "One valley at m = 0: no moment. Fluctuations around it give the RPA.";
  });

  W.bogo = (el) => frame(el, "Bosons with a condensate", "Normal and anomalous self-energy turn a parabola into sound.", [["g", "interaction g n", 0, 2, 0.02, 0.6]], [[560, 280]], (v, [p]) => {
    const e = (k) => k * k / 2, E = (k) => Math.sqrt(e(k) * (e(k) + 2 * v.g)), c = Math.sqrt(v.g);
    plot(p, { x: [0, 3], y: [0, 5], xl: "k", yl: "energy", key: "left", s: [{ p: fn(e, 0, 3), c: "muted", dash: 1, t: "free boson" }, { p: fn((k) => e(k) + v.g, 0, 3), c: "warn", w: 1.6, t: "normal Σ only (gap: wrong)" }, { p: fn(E, 0, 3), t: "with anomalous Σ" }, { p: [[0, 0], [3, 3 * c]], c: "bad", dash: 1, w: 1.3, t: "sound" }] });
    return `Σ₁₁ = 2gn, Σ₁₂ = gn, μ = gn, so Σ₁₁ − Σ₁₂ = μ (Hugenholtz–Pines) and the spectrum has no gap. Sound speed c = ${fx(c)}.`;
  });

  W.rg = (el) => frame(el, "Couplings that flow", "One-loop flow of the pairing coupling and of the spin coupling when high energies are integrated out.", [["g", "bare coupling (negative: attraction)", -0.5, 0.5, 0.01, -0.2]], [[560, 270]], (v, [p]) => {
    const f = (l) => { const x = 1 + v.g * l; return x > 0.05 ? v.g / x : NaN; };
    plot(p, { x: [0, 10], y: [-3, 1], xl: "log (starting scale / energy)", yl: "coupling g(ℓ)", s: [{ p: fn(f, 0, 10, 500) }], h: [{ y: 0 }], v: v.g < 0 ? [{ x: -1 / v.g, t: "instability", c: "bad" }] : [] });
    return v.g < 0 ? `Attraction grows and diverges at ℓ = 1/|g|: the scale D e<sup>−1/|g|</sup> of BCS theory. The self-energy develops a gap there.` : "Repulsion in this channel shrinks to zero as 1/ℓ. That's why a Fermi liquid survives strong repulsion.";
  });

  W.pade = (el) => frame(el, "From imaginary to real frequency", "Data on the Matsubara axis hardly change when the real spectrum changes a lot.", [["s", "distance of the two peaks", 0, 2, 0.02, 1], ["T", "temperature", 0.02, 0.5, 0.01, 0.1]], [[380, 270], [380, 270]], (v, [p, q]) => {
    const w0 = 0.25, A = (w) => 0.5 * (lor(w - v.s / 2, w0) + lor(w + v.s / 2, w0)), G = (y) => { const a = y + w0; return -a / (a * a + v.s * v.s / 4); }, G1 = (y) => { const W = Math.sqrt(w0 * w0 + v.s * v.s / 4); return -1 / (y + W); }, d = []; for (let n = 0; (2 * n + 1) * PI * v.T < 5; n++) { const y = (2 * n + 1) * PI * v.T; d.push({ x: y, y: G(y), r: 4, c: "accent" }); }
    plot(p, { x: [-3, 3], y: [0, 1.4], xl: "ω (real)", yl: "spectral function", s: [{ p: fn(A, -3, 3, 500), c: "accent", t: "two peaks" }, { p: fn((w) => lor(w, Math.sqrt(w0 * w0 + v.s * v.s / 4)), -3, 3, 500), c: "warn", t: "one broad peak" }] });
    plot(q, { x: [0, 5], y: [-4, 0], xl: "ω_n (imaginary axis)", yl: "Im G(iω_n)", key: "none", s: [{ p: fn(G, 0, 5), c: "accent" }, { p: fn(G1, 0, 5), c: "warn", dash: 1 }], dots: d });
    return "The two spectra on the left give nearly the same points on the right. With noise they can't be told apart: analytic continuation is an ill-posed problem.";
  });

  W.sign = (el) => frame(el, "The sign problem", "Average sign of a fermionic Monte Carlo simulation and the work it takes to beat the noise.", [["b", "inverse temperature β", 1, 20, 0.5, 6], ["N", "number of sites", 2, 100, 1, 16, (v) => fx(v, 0)], ["f", "free-energy difference per site", 0.001, 0.2, 0.001, 0.05, (v) => fx(v, 3)]], [[560, 270]], (v, [p]) => {
    const s = (b) => -b * v.N * v.f / Math.LN10;
    plot(p, { x: [1, 20], y: [-12, 0.2], xl: "inverse temperature β", yl: "log₁₀ of the average sign", s: [{ p: fn(s, 1, 20), c: "bad" }], dots: [{ x: v.b, y: Math.max(-12, s(v.b)) }] });
    return `Average sign 10<sup>${fx(s(v.b), 1)}</sup>. For 1% accuracy you need about 10<sup>${fx(4 - 2 * s(v.b), 0)}</sup> independent samples. The cost grows exponentially with size and inverse temperature.`;
  });

  W.sigmamodel = (el) => frame(el, "Order or disorder?", "Left: spin-wave energies on the square lattice. Right: the ordered moment that's left after quantum fluctuations, against spin and dimension.", [["S", "2 S", 1, 6, 1, 1, (v) => fx(v, 0)], ["a", "coupling between planes J⊥ / J", 0, 1, 0.01, 0]], [[380, 270], [330, 270]], (v, [p, q]) => {
    const S = v.S / 2, path = []; for (let i = 0; i <= 60; i++) path.push([i / 60, PI * i / 60, 0]); for (let i = 1; i <= 60; i++) path.push([1 + i / 60, PI, PI * i / 60]); for (let i = 1; i <= 60; i++) path.push([2 + i / 60 * 1.41, PI * (1 - i / 60), PI * (1 - i / 60)]);
    const z = 4 + 2 * v.a, ga = (x, y, c) => (2 * Math.cos(x) + 2 * Math.cos(y) + 2 * v.a * Math.cos(c)) / z, M = v.a ? 40 : 400; let s = 0; for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) for (let k = 0; k < (v.a ? M : 1); k++) { const g = ga(2 * PI * (i + 0.5) / M, 2 * PI * (j + 0.5) / M, 2 * PI * (k + 0.5) / M); s += 0.5 / Math.sqrt(1 - g * g) - 0.5; }
    const d = s / M / M / (v.a ? M : 1); plot(p, { x: [0, 3.41], y: [0, 2.2 * z * S / 2], xl: "Γ → X → M → Γ", yl: "magnon energy / J", s: [{ p: path.map(([t, x, y]) => [t, z * S * Math.sqrt(Math.max(0, 1 - ga(x, y, 0) ** 2))]) }], v: [{ x: 1 }, { x: 2 }] });
    plot(q, { x: [0, 3.2], y: [0, 3.2], xl: "spin S", yl: "ordered moment", s: [{ p: [[0, 0], [3.2, 3.2]], c: "muted", dash: 1 }, { p: [[d, 0], [3.2, 3.2 - d]] }], dots: [{ x: S, y: S - d, c: "warn" }] });
    return `Quantum fluctuations take away <b>${fx(d, 3)}</b>, the same for every spin, so small spins suffer most: ${fx(100 * (1 - d / S), 0)} % of the classical moment is left. ${v.a > 0.02 ? "Coupled planes also order at a finite temperature." : "In a single plane this order exists at T = 0 only."}`;
  });
  W.hall = (el) => frame(el, "Fractions", "Hall resistance (schematic) with plateaus at composite-fermion fillings, and tunnelling into the edge of ν = 1/m.", [["n", "magnetic field (in units of nh/e)", 0.8, 3.6, 0.005, 3, (v) => fx(v, 3)], ["m", "m of the edge (odd)", 1, 5, 2, 3, (v) => fx(v, 0)]], [[380, 270], [330, 270]], (v, [p, q]) => {
    const F = [[1, 1, 0.13], [1, 3, 0.22], [2, 5, 0.08], [3, 7, 0.04], [2, 3, 0.08], [3, 5, 0.045]], hit = (x) => F.find(([a, b, w]) => Math.abs(x - b / a) < w), R = (x) => { const h = hit(x); return h ? h[1] / h[0] : x; }, xs = linspace(0.8, 3.6, 1400), nu = 1 / v.n;
    plot(p, { x: [0.8, 3.6], y: [0.8, 3.6], xl: "field = 1 / filling", yl: "Hall resistance / (h/e²)", s: [{ p: [[0.8, 0.8], [3.6, 3.6]], c: "muted", dash: 1 }, { p: xs.map((x) => [x, R(x)]) }], dots: [{ x: v.n, y: R(v.n), c: "warn" }] });
    const u = linspace(0, 1, 100); plot(q, { x: [0, 1], y: [0, 1], xl: "voltage", yl: "tunnel current (scaled)", s: [{ p: u.map((x) => [x, x]), c: "muted", dash: 1 }, { p: u.map((x) => [x, x ** v.m]) }] });
    const h = hit(v.n), b = 1 - 2 * nu; return `${h ? `Plateau at ν = <b>${h[0]}/${h[1]}</b>${h[1] > 1 ? `: composite fermions fill ${Math.abs(Math.round(h[0] / (h[1] - 2 * h[0]) || 0)) || 1} level(s) in the reduced field. Quasi-particle charge e/${h[1]}` : ", the ordinary integer effect"}.` : `Filling ${fx(nu, 3)}. Effective field for composite fermions: B* = ${fx(b)} B.${Math.abs(b) < 0.02 ? " Zero: a Fermi sea at huge real field." : ""}`} Edge: I ∝ V<sup>${v.m}</sup>${v.m > 1 ? ", no linear conductance at low voltage." : ", ohmic."}`;
  });
  W.chooser = (el) => {
    el.innerHTML = `<div class="w-head"><span class="w-tag">Interactive</span><b>Which self-energy should I use?</b></div><div class="muted small">Answer four questions. The advice follows the comparison of module 34.</div>
      <div class="w-row">What scatters the electron? <select class="a"><option value="ee">other electrons</option><option value="ph">phonons</option><option value="dis">disorder</option><option value="lead">leads or a bath</option><option value="sc">a pair condensate</option></select></div>
      <div class="w-row">How strong is it? <select class="b"><option value="w">weak: smaller than the bandwidth</option><option value="m">comparable</option><option value="s">strong: larger than the bandwidth</option></select></div>
      <div class="w-row">Range or density? <select class="c"><option value="l">long range (Coulomb), normal density</option><option value="s">local (Hubbard), near half filling</option><option value="d">short range, few particles</option></select></div>
      <div class="w-row">State? <select class="d"><option value="eq">equilibrium</option><option value="ne">current or time-dependent</option></select></div><p class="w-say"></p>`;
    const q = (s) => el.querySelector(s), go = () => {
      const a = q(".a").value, b = q(".b").value, c = q(".c").value, d = q(".d").value; let t;
      if (a === "lead") t = "<b>Embedding self-energy</b> Σ = V g V†. Exact. Module 7.";
      else if (a === "sc") t = "<b>Nambu self-energy</b>: a constant off-diagonal Δ for weak coupling, Eliashberg equations for strong coupling. Module 18.";
      else if (a === "dis") t = b === "w" ? "<b>Born or self-consistent Born</b> approximation. Module 8." : c === "d" ? "Few strong scatterers: the <b>T-matrix</b> of one impurity times the concentration. Module 8." : "<b>CPA</b>, the best local theory. It misses localisation. Module 8.";
      else if (a === "ph") t = b === "w" ? "<b>Migdal's</b> diagram (Fan term, with Debye–Waller for energies). Module 16." : b === "m" ? "Metal with large Fermi energy: <b>Migdal–Eliashberg</b>. Few carriers: <b>cumulant</b> or diagrammatic Monte Carlo. Modules 16, 17." : "<b>Lang–Firsov</b> transformation or DMFT with phonons: small polarons. Module 17.";
      else if (c === "l") t = b === "w" ? "<b>GW</b>. For satellites add the cumulant. Modules 12, 15." : b === "m" ? "<b>GW</b> for sp electrons. For d or f shells <b>GW + DMFT</b>. Modules 12, 22." : "Dilute electron gas or Mott insulators: <b>quantum Monte Carlo, DMFT</b>. Modules 21, 33.";
      else if (c === "d") t = "<b>T-matrix</b> (particle–particle ladder): exact in the limit of low density for any strength. Module 13.";
      else t = b === "w" ? "<b>Second Born</b>, near magnetism <b>FLEX</b>. Modules 10, 14." : b === "m" ? "<b>DMFT</b>, with cluster or vertex extensions in 2D. Modules 21, 22." : "<b>DMFT</b> or an expansion around the atom (Hubbard I, t–J model). Modules 21, 23.";
      q(".w-say").innerHTML = t + (d === "ne" ? " Put it on the <b>Keldysh contour</b>: the same diagram, plus Σ<. Modules 26 to 28." : "");
    };
    el.querySelectorAll("select").forEach((s) => (s.onchange = go)); go();
  };
})();
