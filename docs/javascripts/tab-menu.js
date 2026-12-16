// ABOUTME: Hover menus for the top tabs: one frosted-glass panel that moves and
// ABOUTME: resizes between tabs, filled from overrides/partials/tabs-item.html
(function () {
    const OPEN_DELAY = 80; // ms of hover before the first open (passing the bar)
    const CLOSE_DELAY = 160; // ms to cross the gap between tab and panel

    let cleanup = null;

    // `x` in a description becomes <code>x</code>; everything else stays text
    function fillText(span) {
        const parts = span.textContent.split("`");
        span.textContent = "";
        parts.forEach((part, i) => {
            if (!part) return;
            if (i % 2) {
                const code = document.createElement("code");
                code.textContent = part;
                span.appendChild(code);
            } else {
                span.appendChild(document.createTextNode(part));
            }
        });
    }

    function buildPanel(template) {
        const panel = document.createElement("div");
        panel.className = "jaff-tab-menu__panel";
        const grid = document.createElement("div");
        grid.className = "jaff-tab-menu__grid";
        grid.appendChild(template.content.cloneNode(true));
        const count = grid.querySelectorAll(".jaff-tab-menu__item").length;
        grid.style.setProperty("--jaff-menu-cols", count > 8 ? 3 : 2);
        grid.querySelectorAll(".jaff-tab-menu__text").forEach(fillText);
        panel.appendChild(grid);

        return panel;
    }

    function init() {
        if (cleanup) cleanup();
        cleanup = null;

        const tabs = document.querySelector(".md-tabs");
        if (!tabs || !window.matchMedia("(hover: hover)").matches) return;
        const items = [...tabs.querySelectorAll(".md-tabs__item")];
        const order = new Map(items.map((li, i) => [li, i]));

        const viewport = document.createElement("div");
        viewport.className = "jaff-tab-menu";
        viewport.setAttribute("role", "menu");
        document.body.appendChild(viewport);

        const panels = new Map();
        items.forEach((li) => {
            const template = li.querySelector("template.jaff-tab-menu-data");
            if (!template) return;
            const panel = buildPanel(template);
            viewport.appendChild(panel);
            panels.set(li, panel);
        });

        let current = null;
        let openTimer = null;
        let closeTimer = null;

        function place(li, panel) {
            const width = panel.offsetWidth;
            const height = panel.offsetHeight;
            const tab = li.getBoundingClientRect();
            const bar = tabs.getBoundingClientRect();
            const centre = tab.left + tab.width / 2;
            const left = Math.max(
                16,
                Math.min(window.innerWidth - width - 16, centre - width / 2),
            );
            viewport.style.top = `${bar.bottom + 8}px`;
            viewport.style.left = `${left}px`;
            viewport.style.width = `${width}px`;
            viewport.style.height = `${height}px`;
        }

        function show(li) {
            clearTimeout(closeTimer);
            const panel = panels.get(li);
            if (!panel) {
                hide();
                return;
            }
            if (li === current) return;

            const wasOpen = viewport.classList.contains("jaff-tab-menu--open");
            const previous = current && panels.get(current);
            const direction = current ? Math.sign(order.get(li) - order.get(current)) : 0;

            panels.forEach((p) => {
                if (p !== previous && p !== panel) p.className = "jaff-tab-menu__panel";
            });
            if (previous) {
                previous.className = "jaff-tab-menu__panel";
                previous.classList.add(direction > 0 ? "jaff-out-left" : "jaff-out-right");
            }
            panel.className = "jaff-tab-menu__panel";
            if (wasOpen && direction) {
                panel.classList.add(direction > 0 ? "jaff-in-right" : "jaff-in-left");
            }

            // First open: appear in place; afterwards the box glides to the new tab
            viewport.classList.toggle("jaff-tab-menu--snap", !wasOpen);
            place(li, panel);
            void viewport.offsetWidth;
            viewport.classList.remove("jaff-tab-menu--snap");
            viewport.classList.add("jaff-tab-menu--open");
            requestAnimationFrame(() => {
                panel.classList.remove("jaff-in-left", "jaff-in-right");
                panel.classList.add("jaff-tab-menu__panel--active");
            });
            current = li;
        }

        function hide() {
            clearTimeout(openTimer);
            viewport.classList.remove("jaff-tab-menu--open");
            panels.forEach((p) => (p.className = "jaff-tab-menu__panel"));
            current = null;
        }

        function scheduleShow(li) {
            clearTimeout(closeTimer);
            clearTimeout(openTimer);
            if (current) show(li);
            else openTimer = setTimeout(() => show(li), OPEN_DELAY);
        }

        function scheduleHide() {
            clearTimeout(openTimer);
            clearTimeout(closeTimer);
            closeTimer = setTimeout(hide, CLOSE_DELAY);
        }

        const listeners = [];
        function on(target, type, fn) {
            target.addEventListener(type, fn);
            listeners.push(() => target.removeEventListener(type, fn));
        }

        items.forEach((li) => {
            on(li, "mouseenter", () => scheduleShow(li));
            on(li, "mouseleave", scheduleHide);
            on(li, "focusin", () => show(li));
        });
        on(viewport, "mouseenter", () => clearTimeout(closeTimer));
        on(viewport, "mouseleave", scheduleHide);
        on(viewport, "click", hide);
        on(document, "keydown", (e) => {
            if (e.key === "Escape") hide();
        });
        on(document, "focusin", (e) => {
            if (!tabs.contains(e.target) && !viewport.contains(e.target)) hide();
        });
        on(window, "scroll", hide);
        on(window, "resize", hide);

        cleanup = () => {
            listeners.forEach((off) => off());
            viewport.remove();
        };
    }

    if (typeof document$ !== "undefined") {
        document$.subscribe(init);
    } else {
        document.addEventListener("DOMContentLoaded", init);
    }
})();
