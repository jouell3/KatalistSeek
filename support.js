/**
 * support.js — minimal runtime for the design-tool ".dc.html" pages.
 *
 * The pages were authored in a design tool that ships its own (proprietary) runtime, also called
 * support.js, which was NOT part of the export. This is a clean, self-contained reimplementation of
 * exactly the surface those pages use, so KatalistSeek.dc.html runs standalone (mock or live) with
 * no design-tool dependency — which is the direction this project is moving anyway.
 *
 * Framework surface implemented (everything KatalistSeek.dc.html relies on):
 *   • <x-dc> …template… </x-dc>            root; its <helmet> children are hoisted into <head>.
 *   • <script type="text/x-dc" data-dc-script>  defines `class Component extends DCLogic`.
 *   • DCLogic                              base class: this.state, this.setState(patch|fn), and the
 *                                          optional componentDidMount()/renderVals() lifecycle.
 *   • {{ dotted.path }}                     interpolation in text, attributes, and event handlers,
 *                                          resolved against the object returned by renderVals().
 *   • style="{{ obj }}"                     a whole-expression style object -> CSS (camelCase->kebab);
 *                                          style="a:b;c:{{ x }}"  -> string interpolation.
 *   • onClick / onInput / onKeyDown / …     bound via addEventListener to the resolved function.
 *   • <sc-if value="{{ expr }}">            render children when truthy.
 *   • <sc-for list="{{ arr }}" as="x">      repeat children per item, exposing `x` (nesting works).
 *
 * Re-renders on every setState and preserves input focus/caret so typing in the target field is
 * smooth. hint-* attributes (design-time only) are ignored.
 *
 * Tables: browsers "foster-parent" any non-table element (like <sc-for>) out of a <table>, which
 * would strip the loop wrapper and leave every table empty. So the template is parsed from the
 * page's RAW source with table tags rewritten to <div data-tag="…"> (no foster-parenting), and the
 * real tag is restored when the live node is built. Falls back to the live (already-parsed) DOM if
 * the source can't be fetched — non-table pages still work in that case.
 */
(function () {
  "use strict";

  const FRAGMENTS = {};   // name -> <sc-template> element whose childNodes are the reusable fragment

  class DCLogic {
    setState(patch) {
      const next = typeof patch === "function" ? patch(this.state) : patch;
      Object.assign(this.state, next);
      if (this.__host) this.__host.render();
    }
  }
  window.DCLogic = DCLogic;

  // ---- expression + interpolation ------------------------------------------
  function resolve(expr, scope) {
    expr = (expr || "").trim();
    if (expr === "") return undefined;
    if (expr === "true") return true;
    if (expr === "false") return false;
    if (expr === "null") return null;
    if (/^-?\d+(\.\d+)?$/.test(expr)) return Number(expr);
    if (/^'.*'$/.test(expr) || /^".*"$/.test(expr)) return expr.slice(1, -1);
    let cur = scope;
    for (const part of expr.split(".")) {
      if (cur == null) return undefined;
      cur = cur[part];
    }
    return cur;
  }

  const BRACES = /\{\{([^}]+)\}\}/g;
  const interp = (str, scope) =>
    str.replace(BRACES, (_, e) => {
      const v = resolve(e, scope);
      return v == null ? "" : String(v);
    });
  const wholeExpr = (str) => {
    const m = (str || "").trim().match(/^\{\{([^}]+)\}\}$/);
    return m ? m[1] : null;
  };

  function styleToCss(obj) {
    if (typeof obj === "string") return obj;
    if (!obj || typeof obj !== "object") return "";
    return Object.keys(obj)
      .map((k) => k.replace(/[A-Z]/g, (m) => "-" + m.toLowerCase()) + ":" + obj[k])
      .join(";");
  }

  const EVENTS = {
    onclick: "click", oninput: "input", onkeydown: "keydown", onkeyup: "keyup",
    onchange: "change", onblur: "blur", onfocus: "focus", onsubmit: "submit",
    onmousedown: "mousedown", onmouseup: "mouseup", ontoggle: "toggle",
  };

  // Boolean HTML attributes: presence = true. We must OMIT them when falsy (setAttribute("open","")
  // still opens a <details>), so a state-driven `open="{{ expr }}"` can both open AND close across
  // re-renders — otherwise a native <details> re-rendered by setState always collapses.
  const BOOL_ATTRS = new Set(["open", "checked", "disabled", "selected", "readonly", "hidden"]);

  // ---- template -> live DOM -------------------------------------------------
  function processNode(node, scope, out, ctx) {
    if (node.nodeType === 3) {
      out.appendChild(document.createTextNode(interp(node.nodeValue, scope)));
      return;
    }
    if (node.nodeType !== 1) return; // comments etc.

    const tag = node.tagName.toLowerCase();

    if (tag === "helmet") {
      if (!ctx.helmetDone) {
        Array.from(node.childNodes).forEach((c) => document.head.appendChild(c.cloneNode(true)));
        ctx.helmetDone = true;
      }
      return;
    }
    if (tag === "sc-if") {
      if (resolve(wholeExpr(node.getAttribute("value")) || "", scope)) {
        Array.from(node.childNodes).forEach((c) => processNode(c, scope, out, ctx));
      }
      return;
    }
    if (tag === "sc-for") {
      const list = resolve(wholeExpr(node.getAttribute("list")) || "", scope) || [];
      const as = node.getAttribute("as") || "item";
      for (const item of list) {
        const child = Object.create(scope); // prototype chain keeps outer vars resolvable
        child[as] = item;
        Array.from(node.childNodes).forEach((c) => processNode(c, child, out, ctx));
      }
      return;
    }
    // <sc-template name="X">…</sc-template> defines a reusable fragment (collected at boot, removed
    // from the render tree). <sc-include name="X"> expands it here with the CURRENT scope, so the
    // same markup can be a single source of truth across pages (e.g. the Mode-1/Mode-2 family panel).
    if (tag === "sc-template") return;
    if (tag === "sc-include") {
      const frag = FRAGMENTS[node.getAttribute("name")];
      if (frag) Array.from(frag.childNodes).forEach((c) => processNode(c, scope, out, ctx));
      return;
    }

    // table tags were rewritten to <div data-tag="td"> upstream — restore the real element here.
    const dataTag = node.getAttribute("data-tag");
    const el = document.createElement(dataTag || tag);
    for (const attr of Array.from(node.attributes)) {
      const lname = attr.name.toLowerCase();
      const val = attr.value;
      if (lname === "data-tag" || lname.startsWith("hint-")) continue;
      if (EVENTS[lname]) {
        const fnExpr = wholeExpr(val);
        const fn = fnExpr != null ? resolve(fnExpr, scope) : null;
        if (typeof fn === "function") el.addEventListener(EVENTS[lname], fn);
        continue;
      }
      if (lname === "style") {
        const we = wholeExpr(val);
        el.setAttribute("style", we != null ? styleToCss(resolve(we, scope)) : interp(val, scope));
        continue;
      }
      if (BOOL_ATTRS.has(lname)) {
        const we = wholeExpr(val);
        const v = we != null ? resolve(we, scope) : interp(val, scope);
        if (v && v !== "false") el.setAttribute(lname, "");   // truthy -> present; falsy -> omit
        continue;
      }
      if (lname === "data-src") {
        // template uses data-src so the browser never eager-fetches the literal "{{ … }}" URL;
        // resolve it to the real src here (empty -> omit, so no broken-image request).
        const src = interp(val, scope);
        if (src) el.setAttribute("src", src);
        continue;
      }
      const resolved = interp(val, scope);
      el.setAttribute(attr.name, resolved);
      if (lname === "value" && (tag === "input" || tag === "textarea")) el.value = resolved;
    }
    Array.from(node.childNodes).forEach((c) => processNode(c, scope, el, ctx));
    out.appendChild(el);
  }

  // ---- host: mount + re-render ---------------------------------------------
  class Host {
    constructor(xdc, ComponentClass, template) {
      this.xdc = xdc;
      this.template = template; // pristine template root whose childNodes are the page body
      this.ctx = { helmetDone: false };
      this.comp = new ComponentClass();
      this.comp.__host = this;
      xdc.innerHTML = "";
    }

    render() {
      const scope = this.comp.renderVals ? this.comp.renderVals() : this.comp.state || {};

      // capture focus/caret so typing isn't interrupted by the full re-render
      const a = document.activeElement;
      let focus = null;
      if (a && this.xdc.contains(a) && (a.tagName === "INPUT" || a.tagName === "TEXTAREA")) {
        focus = { tag: a.tagName.toLowerCase(), ph: a.getAttribute("placeholder"),
                  start: a.selectionStart, end: a.selectionEnd, value: a.value };
      }

      const frag = document.createDocumentFragment();
      Array.from(this.template.childNodes).forEach((c) => processNode(c, scope, frag, this.ctx));
      this.xdc.innerHTML = "";
      this.xdc.appendChild(frag);

      if (focus) {
        const sel = focus.tag + (focus.ph ? `[placeholder="${(window.CSS && CSS.escape ? CSS.escape(focus.ph) : focus.ph)}"]` : "");
        const next = this.xdc.querySelector(sel);
        if (next) {
          next.focus();
          try { next.value = focus.value; next.setSelectionRange(focus.start, focus.end); } catch (e) {}
        }
      }
    }

    mount() {
      this.render();
      if (this.comp.componentDidMount) this.comp.componentDidMount();
    }
  }

  const TABLE_TAGS = "table|thead|tbody|tfoot|tr|td|th|caption|colgroup";
  function rewriteTables(html) {
    return html
      .replace(new RegExp("<(" + TABLE_TAGS + ")\\b", "gi"), '<div data-tag="$1"')
      .replace(new RegExp("</(" + TABLE_TAGS + ")\\s*>", "gi"), "</div>");
  }

  async function buildTemplate(xdc) {
    // Parse from raw source (table tags neutralised) so <sc-for> inside tables survives.
    try {
      const src = await fetch(location.href, { cache: "no-store" }).then((r) => r.text());
      const m = src.match(/<x-dc[^>]*>([\s\S]*?)<\/x-dc>/i);
      if (!m) throw new Error("<x-dc> not found in page source");
      // A <template>'s content is inert (parsed but not rendered), so <img> tags don't eager-fetch.
      const holder = document.createElement("template");
      holder.innerHTML = rewriteTables(m[1]);
      // Collect reusable <sc-template name="X"> fragments and remove them from the render tree.
      Array.from(holder.content.querySelectorAll("sc-template")).forEach((t) => {
        FRAGMENTS[t.getAttribute("name")] = t;
        t.remove();
      });
      return holder.content;
    } catch (e) {
      console.warn("[support] raw-source parse failed; falling back to live DOM (tables may be empty):", e);
      return xdc.cloneNode(true);
    }
  }

  async function boot() {
    const xdc = document.querySelector("x-dc");
    const script = document.querySelector('script[type="text/x-dc"][data-dc-script]');
    if (!xdc || !script) {
      console.error("[support] no <x-dc> or data-dc-script found");
      return;
    }
    try {
      const template = await buildTemplate(xdc);
      const ComponentClass = new Function("DCLogic", script.textContent + "\n; return Component;")(DCLogic);
      new Host(xdc, ComponentClass, template).mount();
    } catch (e) {
      console.error("[support] boot failed:", e);
    }
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
