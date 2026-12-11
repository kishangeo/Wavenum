// Wavenum website: menu on narrow screens, older release notes folded, the screenshot viewer
// and the fade-in of sections. (Shared with the Glyphbind website.)
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
(function () {
  "use strict";
  document.documentElement.classList.add("js");

  // Narrow screens: the menu button opens and closes the links; following one closes it.
  const menuBtn = document.querySelector(".menu-btn");
  const nav = document.getElementById("main-nav");
  if (menuBtn && nav) {
    const setMenu = (open) => {
      nav.classList.toggle("open", open);
      menuBtn.setAttribute("aria-expanded", String(open));
      menuBtn.textContent = open ? "Close" : "Menu";
    };
    menuBtn.addEventListener("click", () => setMenu(!nav.classList.contains("open")));
    nav.addEventListener("click", (e) => {
      if (e.target.tagName === "A" && nav.classList.contains("open")) setMenu(false);
    });
    // Escape closes the open menu and gives focus back to its button.
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && nav.classList.contains("open")) {
        setMenu(false);
        menuBtn.focus();
      }
    });
  }

  // Release notes: the latest three; the older ones behind one button (they were about
  // 16 phone screens between the features and Download).
  const older = Array.from(document.querySelectorAll("#releases .release")).slice(3);
  if (older.length) {
    older.forEach((a) => (a.hidden = true));
    const more = document.createElement("button");
    more.type = "button";
    more.className = "btn btn-ghost";
    more.textContent = "Show " + older.length + " older releases";
    more.addEventListener("click", () => {
      older.forEach((a) => (a.hidden = false));
      more.remove();
    });
    document.getElementById("releases").append(more);
  }

  // Screenshot viewer: every app screenshot on the page opens large; arrows and keys go
  // through them in page order.
  const viewer = document.getElementById("viewer");
  const vImg = document.getElementById("viewer-img");
  const vCap = document.getElementById("viewer-caption");
  const vCount = document.getElementById("viewer-count");
  const shots = [];
  document.querySelectorAll(".hero-shot img, .spot-shot img, .shot").forEach((el) => {
    const img = el.tagName === "IMG" ? el : el.querySelector("img");
    const src = new URL(el.dataset.full || img.getAttribute("src"), location.href).href;
    if (shots.some((s) => s.src === src)) {
      // The same picture twice on the page opens the same slide.
      const k = shots.findIndex((s) => s.src === src);
      bind(el, k);
      return;
    }
    shots.push({ src, alt: img.alt, caption: el.dataset.caption || img.alt });
    bind(el, shots.length - 1);
  });
  let at = 0;
  function bind(el, k) {
    el.classList.add("zoomable");
    if (el.tagName === "IMG") {
      el.tabIndex = 0;
      el.setAttribute("role", "button");
      el.addEventListener("keydown", (e) => {
        if (e.key === "Enter" || e.key === " ") {
          e.preventDefault();
          show(k);
        }
      });
    }
    el.addEventListener("click", () => show(k));
  }
  function show(k) {
    at = (k + shots.length) % shots.length;
    const s = shots[at];
    vImg.src = s.src;
    vImg.alt = s.alt;
    vCap.textContent = s.caption;
    vCount.textContent = at + 1 + " / " + shots.length;
    if (!viewer.open) {
      if (typeof viewer.showModal === "function") {
        viewer.showModal();
        // An entry of its own, so the browser's Back closes the viewer.
        if (!(history.state && history.state.viewer)) history.pushState({ viewer: true }, "");
      } else window.open(s.src, "_blank", "noopener");
    }
  }
  // Closing with Close or Escape takes the entry away again (backPending: that Back is ours,
  // and if a shot was opened again before it arrived, the viewer keeps an entry).
  let backPending = false;
  window.addEventListener("popstate", () => {
    if (backPending) {
      backPending = false;
      if (viewer.open) history.pushState({ viewer: true }, "");
    } else if (viewer.open) viewer.close();
  });
  let closedAt = 0;
  viewer.addEventListener("close", () => {
    closedAt = Date.now();
    if (history.state && history.state.viewer) {
      backPending = true;
      history.back();
    }
  });
  // The second click of a double-click on Close must not reach the page behind. The dialog's
  // close event comes a moment after the click, so the click itself starts the guard too.
  viewer.querySelector(".close").addEventListener("click", () => (closedAt = Date.now()));
  document.addEventListener(
    "click",
    (e) => {
      if (Date.now() - closedAt < 400) {
        e.preventDefault();
        e.stopPropagation();
      }
    },
    true
  );
  document.getElementById("viewer-prev").addEventListener("click", () => show(at - 1));
  document.getElementById("viewer-next").addEventListener("click", () => show(at + 1));
  viewer.addEventListener("keydown", (e) => {
    if (e.key === "ArrowLeft") show(at - 1);
    if (e.key === "ArrowRight") show(at + 1);
  });
  viewer.addEventListener("click", (e) => {
    if (e.target === viewer) {
      closedAt = Date.now();
      viewer.close();
    }
  });
  // Swipe on touch screens.
  let x0 = null;
  viewer.addEventListener("touchstart", (e) => (x0 = e.touches[0].clientX), { passive: true });
  viewer.addEventListener("touchend", (e) => {
    if (x0 === null) return;
    const dx = e.changedTouches[0].clientX - x0;
    if (Math.abs(dx) > 50) show(at + (dx < 0 ? 1 : -1));
    x0 = null;
  });

  // Fade sections in once, as they come into view.
  const items = document.querySelectorAll(".reveal");
  if ("IntersectionObserver" in window) {
    const io = new IntersectionObserver(
      (entries) => {
        entries.forEach((e) => {
          if (e.isIntersecting) {
            e.target.classList.add("in");
            io.unobserve(e.target);
          }
        });
      },
      { rootMargin: "0px 0px -8% 0px", threshold: 0.08 }
    );
    items.forEach((el) => io.observe(el));
  } else {
    items.forEach((el) => el.classList.add("in"));
  }
})();
