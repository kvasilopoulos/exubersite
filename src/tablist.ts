// Keyboard behaviour of the language tabs (CodeTabs.astro, LangTabs.astro):
// one tab of a set is in the tab order, and the arrow keys, Home and End move
// between them, as the ARIA tabs pattern asks.
export function selectTab(tabs: HTMLElement[], active: HTMLElement) {
  for (const t of tabs) {
    t.setAttribute("aria-selected", String(t === active));
    t.tabIndex = t === active ? 0 : -1;
  }
}

export function arrowKeys(list: HTMLElement) {
  list.addEventListener("keydown", (e) => {
    const tabs = [...list.querySelectorAll<HTMLElement>("[role=tab]")];
    const i = tabs.indexOf(document.activeElement as HTMLElement);
    const to = { ArrowRight: i + 1, ArrowLeft: i - 1, Home: 0, End: tabs.length - 1 }[e.key];
    if (i < 0 || to === undefined) return;
    e.preventDefault();
    const tab = tabs[(to + tabs.length) % tabs.length];
    tab.focus();
    tab.click();
  });
}
