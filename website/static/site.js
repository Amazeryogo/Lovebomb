// The site works without this file. It adds answers without a page reload, copy buttons and a shortcut.
(() => {
  const answer = document.getElementById("answer");

  async function solve(form) {
    const button = form.querySelector(".go");
    const label = button.textContent;
    button.disabled = true;
    button.textContent = "Working…";
    answer.setAttribute("aria-busy", "true");
    if (form.dataset.wait) answer.innerHTML = '<p class="note"></p>', answer.firstChild.textContent = form.dataset.wait;
    try {
      const reply = await fetch(form.action, {method: "POST", body: new FormData(form), headers: {"X-Fragment": "1"}});
      answer.innerHTML = await reply.text();          // built and escaped by the server's own templates
    } catch {
      answer.innerHTML = '<pre class="error" role="alert">The server could not be reached. Check that it is running, then try again.</pre>';
    } finally {
      answer.removeAttribute("aria-busy");
      button.disabled = false;
      button.textContent = label;
      if (matchMedia("(max-width: 56rem)").matches) answer.scrollIntoView({block: "start"});
    }
  }

  for (const form of document.querySelectorAll("form[data-live]")) {
    form.addEventListener("submit", (e) => { e.preventDefault(); solve(form); });
  }

  document.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && (e.metaKey || e.ctrlKey) && e.target.form) { e.preventDefault(); e.target.form.requestSubmit(); }
  });

  document.addEventListener("click", async (e) => {
    const copy = e.target.closest("[data-copy]");
    if (copy) {
      try { await navigator.clipboard.writeText(copy.dataset.copy); copy.textContent = "Copied"; }
      catch { copy.textContent = "Can't copy"; }
      setTimeout(() => { copy.textContent = "Copy"; }, 1500);
    }
    const fill = e.target.closest("[data-fill]");
    if (fill && !e.metaKey && !e.ctrlKey) {
      e.preventDefault();
      const box = document.getElementById("text");
      box.value = fill.dataset.fill;
      box.form.requestSubmit();
    }
  });

  // Show only the boxes that go with the chosen option.
  function match(form) {
    for (const el of form.querySelectorAll("[data-for]")) {
      el.hidden = !form.querySelector(`input[type=radio][value="${el.dataset.for}"]`).checked;
    }
  }
  for (const form of document.querySelectorAll("form")) {
    if (form.querySelector("[data-for]")) { form.addEventListener("change", () => match(form)); match(form); }
  }
})();
