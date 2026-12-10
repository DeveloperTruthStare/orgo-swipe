(() => {
  "use strict";

  const DECK_INFO = {
    rs: {
      prompt: "Assign the configuration of the chirality center",
      left: "S", right: "R", leftVal: "S", rightVal: "R",
    },
    chiral: {
      prompt: "Is this molecule chiral?",
      left: "No", right: "Yes", leftVal: "N", rightVal: "Y",
    },
  };
  // spaced-repetition gaps, measured in cards answered (Leitner boxes)
  const GAPS = [4, 10, 25, 60, 130, 260];
  const MASTERED_BOX = 3;
  const SWIPE_PX = 90;
  const STORE = "orgoswipe.v1";

  const $ = (id) => document.getElementById(id);
  const el = {
    card: $("card"), back: $("cardBack"), mol: $("mol"), banner: $("banner"), answer: $("answer"),
    stampL: $("stampL"), stampR: $("stampR"), prompt: $("prompt"),
    btnL: $("btnL"), btnR: $("btnR"), lblL: $("lblL"), lblR: $("lblR"),
    choices: $("choices"), next: $("btnNext"),
    streak: $("stStreak"), acc: $("stAcc"), mastered: $("stMastered"), masteredLbl: $("stMasteredLbl"),
    sheet: $("sheet"),
  };

  // ------------------------------------------------------------ state
  let store = load();
  let deckKey = store.deck in DECK_INFO ? store.deck : "rs";
  let current = null;       // card object
  let revealed = false;
  let autoTimer = null;

  function load() {
    try { return JSON.parse(localStorage.getItem(STORE)) || {}; } catch { return {}; }
  }
  function save() {
    try { localStorage.setItem(STORE, JSON.stringify(store)); } catch {}
  }
  function deckState(k = deckKey) {
    store.decks = store.decks || {};
    return (store.decks[k] = store.decks[k] ||
      { step: 0, cards: {}, answered: 0, correct: 0, streak: 0, best: 0, order: null, recent: [] });
  }
  const cards = (k = deckKey) => window.DECKS[k];

  // ------------------------------------------------------------ scheduling
  function pickNext() {
    const ds = deckState(), all = cards();
    if (!ds.order || ds.order.length !== all.length) {
      ds.order = shuffle(all.map((c) => c.id));
    }
    const byId = new Map(all.map((c) => [c.id, c]));
    const recent = new Set(ds.recent || []);
    // 1. most overdue card that has been seen
    let best = null;
    for (const [id, s] of Object.entries(ds.cards)) {
      if (!byId.has(id) || recent.has(id)) continue;
      if (s.due <= ds.step && (!best || s.due < best.due)) best = { id, due: s.due };
    }
    if (best) return byId.get(best.id);
    // 2. a new card
    const fresh = ds.order.find((id) => !ds.cards[id] && !recent.has(id));
    if (fresh) return byId.get(fresh);
    // 3. everything seen and nothing due: the soonest-due card
    let soon = null;
    for (const [id, s] of Object.entries(ds.cards)) {
      if (!byId.has(id) || recent.has(id)) continue;
      if (!soon || s.due < soon.due) soon = { id, due: s.due };
    }
    return byId.get(soon ? soon.id : ds.order[0]);
  }

  function grade(card, ok) {
    const ds = deckState();
    const s = ds.cards[card.id] || { box: 0, due: 0, n: 0, r: 0 };
    s.n++; ds.answered++; ds.step++;
    if (ok) {
      s.r++; ds.correct++; ds.streak++; ds.best = Math.max(ds.best, ds.streak);
      // known on first sight: skip the short learning gaps
      s.box = s.n === 1 ? 2 : Math.min(s.box + 1, GAPS.length - 1);
    } else {
      ds.streak = 0; s.box = 0;
    }
    s.due = ds.step + GAPS[ok ? s.box : 0];
    ds.cards[card.id] = s;
    ds.recent = [card.id, ...(ds.recent || [])].slice(0, 2);
    save();
  }

  function shuffle(a) {
    for (let i = a.length - 1; i > 0; i--) {
      const j = Math.floor(Math.random() * (i + 1));
      [a[i], a[j]] = [a[j], a[i]];
    }
    return a;
  }

  // ------------------------------------------------------------ rendering
  function renderStats(bump) {
    const ds = deckState(), all = cards();
    const mastered = all.filter((c) => (ds.cards[c.id]?.box || 0) >= MASTERED_BOX).length;
    el.streak.textContent = ds.streak;
    el.acc.textContent = ds.answered ? Math.round((100 * ds.correct) / ds.answered) + "%" : "–";
    el.mastered.textContent = mastered;
    el.masteredLbl.textContent = "of " + all.length;
    if (bump) {
      const s = el.streak.parentElement;
      s.classList.remove("bump"); void s.offsetWidth; s.classList.add("bump");
    }
  }

  function renderTabs() {
    document.querySelectorAll(".tab").forEach((t) =>
      t.classList.toggle("active", t.dataset.deck === deckKey));
    const info = DECK_INFO[deckKey];
    el.lblL.textContent = info.left; el.lblR.textContent = info.right;
    el.stampL.textContent = info.left.toUpperCase(); el.stampR.textContent = info.right.toUpperCase();
    el.prompt.textContent = info.prompt;
  }

  function showCard(card) {
    current = card; revealed = false;
    clearTimeout(autoTimer);
    el.card.classList.remove("revealed", "anim");
    el.card.style.transform = ""; el.card.style.opacity = "";
    el.mol.innerHTML = card.svg;
    el.banner.className = "banner"; el.banner.innerHTML = "";
    el.answer.innerHTML = "";
    el.stampL.style.opacity = 0; el.stampR.style.opacity = 0;
    el.choices.hidden = false; el.next.hidden = true;
    // entrance
    el.card.style.transform = "scale(.94) translateY(14px)";
    el.card.style.opacity = ".5";
    requestAnimationFrame(() => requestAnimationFrame(() => {
      el.card.classList.add("anim");
      el.card.style.transform = ""; el.card.style.opacity = "";
    }));
  }

  const SVGNS = "http://www.w3.org/2000/svg";
  function svgEl(tag, attrs, parent) {
    const n = document.createElementNS(SVGNS, tag);
    for (const k in attrs) n.setAttribute(k, attrs[k]);
    parent && parent.appendChild(n);
    return n;
  }
  const PCOL = { p1: "#d7263d", p2: "#f08c00", p3: "#2b9348", p4: "#3a6ea5" };

  function drawNotes(card) {
    const g = svgEl("g", {}, el.mol);
    for (const n of card.notes) {
      if (n.k === "lab") {
        const b = svgEl("g", { class: "lab-badge" }, g);
        const w = n.t.length * 11 + 12;
        svgEl("rect", { x: n.x - w / 2, y: n.y - 11, width: w, height: 22, rx: 6 }, b);
        svgEl("text", { x: n.x, y: n.y + 0.5 }, b).textContent = n.t;
      } else {
        const b = svgEl("g", { class: "note-badge" }, g);
        svgEl("circle", { cx: n.x, cy: n.y, r: 11, fill: "#fff", stroke: PCOL[n.k] }, b);
        svgEl("text", { x: n.x, y: n.y + 0.5, fill: PCOL[n.k] }, b).textContent = n.t;
      }
    }
  }

  function rsExplain(card) {
    const dirWord = card.sense === "cw" ? "clockwise" : "counter‑clockwise";
    const naive = card.sense === "cw" ? "R" : "S";
    let how;
    const where4 = card.hImp
      ? (card.h4 === "back" ? "The implied H (#4) points away from you (a drawn bond is wedged)"
                            : "The implied H (#4) points toward you (a drawn bond is dashed)")
      : (card.h4 === "back" ? "#4 is on a dash, pointing away from you" : "#4 is on a wedge, pointing toward you");
    if (card.h4 === "back") {
      how = `${where4}, so read it directly: 1→2→3 runs ${dirWord} → <b>${card.a}</b>.`;
    } else if (card.h4 === "front") {
      how = `${where4}. 1→2→3 looks ${dirWord} (${naive}), so reverse it → <b>${card.a}</b>.`;
    } else {
      how = `#4 lies in the plane here. Swap #4 with the group on the dash, read 1→2→3, then reverse → <b>${card.a}</b>.`;
    }
    const pri = `<div class="pri">Priority: <span class="chip c1">1</span>&gt;<span class="chip c2">2</span>&gt;<span class="chip c3">3</span>&gt;<span class="chip c4">4</span>${card.hImp ? " &nbsp;(#4 = implied H)" : ""}</div>`;
    return pri + `<div>${how}</div>`;
  }

  function reveal(choiceVal) {
    const card = current, info = DECK_INFO[deckKey];
    const ok = choiceVal === card.a;
    revealed = true;
    grade(card, ok);
    renderStats(ok);
    const answerWord = deckKey === "rs" ? card.a
      : (card.a === "Y" ? "Chiral" : "Achiral");
    el.banner.className = "banner " + (ok ? "good" : "bad");
    el.banner.innerHTML = (ok ? "✓ Correct" : "✗ Not quite") + `<span class="big">${answerWord}</span>`;
    drawNotes(card);
    let html = card.name ? `<div class="name">${card.name}</div>` : "";
    html += deckKey === "rs" ? rsExplain(card) : `<div>${card.why}</div>`;
    html += `<div class="tap-hint">${ok ? "Tap or swipe for the next card" : "Tap Next or swipe to continue"}</div>`;
    if (ok && store.auto !== false) html += `<div class="autobar" id="autobar"></div>`;
    el.answer.innerHTML = html;
    el.card.classList.add("revealed");
    el.choices.hidden = true; el.next.hidden = false;
    if (navigator.vibrate) navigator.vibrate(ok ? 15 : [30, 40, 30]);
    if (ok && store.auto !== false) {
      const bar = $("autobar");
      const ms = 2600;
      bar.style.animationDuration = ms + "ms";
      bar.classList.add("run");
      autoTimer = setTimeout(advance, ms);
    }
  }

  function pauseAuto() {
    if (!autoTimer) return false;
    clearTimeout(autoTimer); autoTimer = null;
    const bar = $("autobar"); if (bar) bar.remove();
    return true;
  }

  function advance(dir = 0) {
    clearTimeout(autoTimer); autoTimer = null;
    const next = pickNext();
    if (dir) {
      // fly the answered card off screen, then bring in the next one
      el.card.classList.add("anim");
      el.card.style.transform = `translateX(${dir * window.innerWidth}px) rotate(${dir * 20}deg)`;
      el.card.style.opacity = "0";
      setTimeout(() => showCard(next), 220);
    } else {
      showCard(next);
    }
  }

  function answer(side) {
    if (!current) return;
    if (revealed) { advance(side === "left" ? -1 : side === "right" ? 1 : 0); return; }
    const info = DECK_INFO[deckKey];
    reveal(side === "left" ? info.leftVal : info.rightVal);
    // settle the card back into place for the reveal
    el.card.classList.add("anim");
    el.card.style.transform = "";
  }

  // ------------------------------------------------------------ gestures
  let drag = null;
  el.card.addEventListener("pointerdown", (e) => {
    if (e.button !== 0) return;
    drag = { x: e.clientX, y: e.clientY, t: performance.now(), dx: 0, moved: false };
    el.card.setPointerCapture(e.pointerId);
    el.card.classList.remove("anim");
  });
  el.card.addEventListener("pointermove", (e) => {
    if (!drag) return;
    drag.dx = e.clientX - drag.x;
    const dy = e.clientY - drag.y;
    if (Math.abs(drag.dx) > 6 || Math.abs(dy) > 6) drag.moved = true;
    if (drag.moved) pauseAuto();
    el.card.style.transform = `translate(${drag.dx}px, ${dy * 0.15}px) rotate(${drag.dx / 18}deg)`;
    if (!revealed) {
      const p = Math.min(Math.abs(drag.dx) / SWIPE_PX, 1);
      el.stampL.style.opacity = drag.dx < 0 ? p : 0;
      el.stampR.style.opacity = drag.dx > 0 ? p : 0;
    }
  });
  const endDrag = (e) => {
    if (!drag) return;
    const d = drag; drag = null;
    const dt = performance.now() - d.t;
    const fast = Math.abs(d.dx) > 40 && Math.abs(d.dx) / dt > 0.6;
    el.stampL.style.opacity = 0; el.stampR.style.opacity = 0;
    if (Math.abs(d.dx) > SWIPE_PX || fast) {
      answer(d.dx < 0 ? "left" : "right");
      return;
    }
    el.card.classList.add("anim");
    el.card.style.transform = "";
    if (!d.moved && revealed && e.type === "pointerup") {
      // a tap: first tap pauses auto-advance, otherwise go to next card
      if (!pauseAuto()) advance();
    }
  };
  el.card.addEventListener("pointerup", endDrag);
  el.card.addEventListener("pointercancel", endDrag);

  el.btnL.addEventListener("click", () => answer("left"));
  el.btnR.addEventListener("click", () => answer("right"));
  el.next.addEventListener("click", () => advance());
  document.addEventListener("keydown", (e) => {
    if (!el.sheet.hidden) { if (e.key === "Escape") el.sheet.hidden = true; return; }
    if (e.key === "ArrowLeft") answer("left");
    else if (e.key === "ArrowRight") answer("right");
    else if ((e.key === " " || e.key === "Enter") && revealed) { e.preventDefault(); advance(); }
  });

  document.querySelectorAll(".tab").forEach((t) => t.addEventListener("click", () => {
    if (t.dataset.deck === deckKey) return;
    deckKey = store.deck = t.dataset.deck; save();
    renderTabs(); renderStats(); showCard(pickNext());
  }));

  $("helpBtn").addEventListener("click", () => { pauseAuto(); el.sheet.hidden = false; });
  $("sheetClose").addEventListener("click", () => (el.sheet.hidden = true));
  el.sheet.addEventListener("click", (e) => { if (e.target === el.sheet) el.sheet.hidden = true; });
  // two-tap reset (confirm() is blocked in some embedded viewers)
  let resetArmed = null;
  const resetBtn = $("resetBtn");
  resetBtn.addEventListener("click", () => {
    if (!resetArmed) {
      resetBtn.textContent = "Tap again to erase this deck's progress";
      resetArmed = setTimeout(() => { resetArmed = null; resetBtn.textContent = "Reset progress for this deck"; }, 3000);
      return;
    }
    clearTimeout(resetArmed); resetArmed = null;
    resetBtn.textContent = "Reset progress for this deck";
    if (store.decks) delete store.decks[deckKey];
    save();
    el.sheet.hidden = true; renderStats(); showCard(pickNext());
  });

  // ------------------------------------------------------------ boot
  renderTabs(); renderStats(); showCard(pickNext());
  if (!store.seenHelp) { store.seenHelp = true; save(); el.sheet.hidden = false; }

  if ("serviceWorker" in navigator && location.protocol !== "file:") {
    window.addEventListener("load", () => {
      navigator.serviceWorker.register("sw.js").catch(() => {});
    });
  }
})();
