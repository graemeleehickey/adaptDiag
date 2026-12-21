document.addEventListener("DOMContentLoaded", function () {
  const header = document.querySelector(".template-article main .page-header");
  if (!header || header.querySelector(".article-print-button")) return;

  if (!header.querySelector(".author")) {
    const author = document.createElement("p");
    author.className = "author d-none d-print-block";
    author.textContent = "Graeme L. Hickey";
    header.querySelector("h1").after(author);
  }

  const controls = document.createElement("div");
  controls.className = "mt-3 d-print-none";
  const button = document.createElement("button");
  button.type = "button";
  button.className = "btn btn-outline-secondary btn-sm article-print-button";
  button.textContent = "Print / Save as PDF";
  button.title = "Expand any code sections you want to include before printing.";
  button.addEventListener("click", () => window.print());
  controls.append(button);
  header.append(controls);
});
