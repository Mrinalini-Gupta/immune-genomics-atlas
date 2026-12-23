"use strict";

let inventory;
let renderEpoch = 0;

const main = document.getElementById("main");
const nav = document.getElementById("navigation");

const localPath = path => "../" + path;

const githubPath = path =>
  "https://github.com/Mrinalini-Gupta/immune-genomics-atlas/blob/main/" +
  path;

function element(tag, text = "", className = "") {
  const node = document.createElement(tag);
  node.textContent = text;
  if (className) node.className = className;
  return node;
}

function link(text, href, className = "") {
  const a = element("a", text, className);
  a.href = href;
  return a;
}

function button(text, callback, className = "button") {
  const b = element("button", text, className);
  b.type = "button";
  b.addEventListener("click", callback);
  return b;
}

function metric(value, label) {
  const card = element("div", "", "metric");
  card.append(element("strong", String(value)), element("span", label));
  return card;
}

function title(name, subtitle) {
  main.replaceChildren(
    element("h1", name),
    element("p", subtitle, "subtitle")
  );
}

function notice(text) {
  return element("div", text, "notice");
}

function formatNumber(value) {
  return new Intl.NumberFormat("en-GB", {
    maximumSignificantDigits: 5
  }).format(value);
}

function drawChart(spec) {
  const panel = element("section", "", "panel");
  panel.append(element("h3", spec.title));

  const chart = element("div", "", "chart");

  const low = Math.min(0, ...spec.points.map(p => p.value));
  const high = Math.max(0, ...spec.points.map(p => p.value));
  const span = high - low || 1;
  const zero = (0 - low) / span * 100;

  for (const point of spec.points) {
    const row = element("div", "", "chart-row");
    const track = element("div", "", "chart-track");

    const axis = element("span", "", "chart-axis");
    axis.style.left = `${zero}%`;

    const bar = element(
      "span", "", "chart-bar" +
      (point.value < 0 ? " negative" : "")
    );

    const endpoint = (point.value - low) / span * 100;

    bar.style.left = `${Math.min(zero, endpoint)}%`;
    bar.style.width = `${Math.abs(endpoint - zero)}%`;

    track.append(axis, bar);

    row.append(
      element("span", point.label),
      track,
      element("span", formatNumber(point.value), "chart-value")
    );

    chart.append(row);
  }

  panel.append(
    chart,
    element("p", spec.unit + " · " + spec.note, "muted"),
    link("Download source table", localPath(spec.source), "button")
  );

  return panel;
}

function openFigure(figure) {
  const dialog = document.getElementById("figure-dialog");
  const image = document.getElementById("dialog-image");

  document.getElementById("dialog-title").textContent = figure.name;

  image.src = localPath(figure.path);
  image.alt = figure.name;

  dialog.showModal();
}

function figureCard(figure) {
  const card = element("article", "", "figure-card");

  const image = element("img");
  image.src = localPath(figure.path);
  image.alt = figure.name;
  image.loading = "lazy";
  image.addEventListener("click", () => openFigure(figure));

  const download = link(
    "Download PNG",
    localPath(figure.path),
    "button"
  );

  download.download = figure.path.split("/").pop();

  card.append(
    image,
    element("h3", figure.name.replaceAll("_", " ")),
    element("p", `${figure.width} × ${figure.height} pixels`, "muted"),
    button("Enlarge", () => openFigure(figure)),
    download
  );

  return card;
}

// Quoted TSV parser. Handles CRLF, quoted tabs, escaped
// quotes and embedded newlines without external dependencies.
function parseTSV(text) {
  const rows = [];
  let row = [], field = "", quoted = false;

  text = text.replace(/^\uFEFF/, "");

  for (let i = 0; i < text.length; i++) {
    const ch = text[i];

    if (quoted) {
      if (ch === '"' && text[i + 1] === '"') {
        field += '"';
        i++;
      } else if (ch === '"') {
        quoted = false;
      } else {
        field += ch;
      }
    } else if (ch === '"' && field === "") {
      quoted = true;
    } else if (ch === "\t") {
      row.push(field);
      field = "";
    } else if (ch === "\n" || ch === "\r") {
      if (ch === "\r" && text[i + 1] === "\n") i++;
      row.push(field);
      rows.push(row);
      row = [];
      field = "";
    } else {
      field += ch;
    }
  }

  if (quoted) throw new Error("Unterminated quoted TSV field");

  if (row.length || field !== "") {
    row.push(field);
    rows.push(row);
  }

  return rows;
}

function compareValues(a, b) {
  const na = Number(a);
  const nb = Number(b);

  if (
    a.trim() !== "" && b.trim() !== "" &&
    Number.isFinite(na) && Number.isFinite(nb)
  ) {
    return na - nb;
  }

  return a.localeCompare(b, "en", { numeric: true });
}

async function showTable(meta, destination) {
  const epoch = renderEpoch;
  const request = Symbol("table");

  destination.request = request;

  const current = () =>
    epoch === renderEpoch && destination.request === request;

  destination.replaceChildren(element("p", "Loading source table…"));

  try {
    const response = await fetch(localPath(meta.path));
    if (!response.ok) throw new Error(`HTTP ${response.status}`);

    const parsed = parseTSV(await response.text());

    if (!current()) return;

    const columns = parsed.shift();
    const rows = parsed;

    if (
      rows.length !== meta.rows ||
      JSON.stringify(columns) !== JSON.stringify(meta.columns) ||
      rows.some(row => row.length !== columns.length)
    ) {
      throw new Error("Table structure differs from scientific inventory");
    }

    const search = element("input");
    search.type = "search";
    search.placeholder = "Search all columns";
    search.setAttribute("aria-label", "Search numerical table");

    const controls = element("div", "", "table-controls");
    const download = link("Download TSV", localPath(meta.path), "button");
    download.download = meta.name;

    const count = element("span", "", "muted");
    const wrapper = element("div", "", "table-wrap");

    let sortColumn = -1;
    let direction = 1;
    let page = 0;

    const pageSize = 100;

    const pagination = element("div", "", "table-controls");

    function renderTable() {
      let filtered = rows.filter(row =>
        row.some(value =>
          value.toLowerCase().includes(search.value.toLowerCase())
        )
      );

      if (sortColumn >= 0) {
        filtered.sort((a, b) =>
          direction * compareValues(a[sortColumn], b[sortColumn])
        );
      }

      const pages = Math.max(1, Math.ceil(filtered.length / pageSize));
      page = Math.max(0, Math.min(page, pages - 1));

      const table = element("table");
      const header = element("thead");
      const headerRow = element("tr");

      columns.forEach((column, index) => {
        const th = element("th");

        th.append(button(
          column +
          (sortColumn === index ? (direction === 1 ? " ↑" : " ↓") : ""),
          () => {
            direction = sortColumn === index ? -direction : 1;
            sortColumn = index;
            page = 0;
            renderTable();
          }
        ));

        headerRow.append(th);
      });

      header.append(headerRow);

      const body = element("tbody");

      for (const row of filtered.slice(page * pageSize, (page + 1) * pageSize)) {
        const tr = element("tr");
        row.forEach(value => tr.append(element("td", value)));
        body.append(tr);
      }

      table.append(header, body);
      wrapper.replaceChildren(table);

      count.textContent = `${filtered.length} of ${rows.length} rows`;

      const prev = button("Previous", () => { page--; renderTable(); });
      const next = button("Next", () => { page++; renderTable(); });

      prev.disabled = page === 0;
      next.disabled = page >= pages - 1;

      pagination.replaceChildren(
        prev,
        element("span", `Page ${page + 1} of ${pages}`),
        next
      );
    }

    search.addEventListener("input", () => {
      page = 0;
      renderTable();
    });

    controls.append(search, download, count);

    destination.replaceChildren(
      element("h3", meta.name),
      controls,
      wrapper,
      pagination
    );

    renderTable();

  } catch (error) {
    if (current()) {
      destination.replaceChildren(
        notice("Unable to load table: " + error.message),
        link("Open original source", githubPath(meta.path), "button")
      );
    }
  }
}

async function showDocumentation(path, destination) {
  try {
    const response = await fetch(localPath(path));
    if (!response.ok) throw new Error(`HTTP ${response.status}`);

    const text = await response.text();

    destination.replaceChildren(
      link("Open formatted documentation on GitHub", githubPath(path), "button"),
      element("pre", text, "documentation")
    );
  } catch (error) {
    destination.replaceChildren(
      notice("Documentation unavailable locally: " + error.message),
      link("Open on GitHub", githubPath(path), "button")
    );
  }
}

function renderOverview() {
  title(
    "Immune Genomics Atlas",
    "Multi-omics research explorer · Mrinalini Gupta"
  );

  const metrics = element("div", "", "metrics");

  metrics.append(
    metric(inventory.counts.modules, "Research modules"),
    metric(inventory.counts.figures, "PNG images"),
    metric(inventory.counts.tables, "Published numerical tables")
  );

  main.append(metrics);

  main.append(notice(
    "Exploratory computational research. Published computational " +
    "validation does not establish independent biological replication, " +
    "clinical validity or therapeutic efficacy."
  ));

  const architecture = element("section", "", "panel");
  const image = element("img", "", "overview-image");

  image.src = localPath(inventory.overview.path);
  image.alt = "Immune Genomics Atlas research architecture";

  architecture.append(
    element("h2", "Research architecture"),
    image,
    link("Enlarge architecture", localPath(inventory.overview.path))
  );

  main.append(architecture, element("h2", "Explore the research"));

  const grid = element("div", "", "module-grid");

  for (const module of inventory.modules) {
    const card = link("", "#" + module.id, "module-card");

    card.append(
      element("h3", module.title),
      element("p", module.subtitle),
      element(
        "span",
        `${module.figures.length} figures · ${module.tables.length} tables`,
        "muted"
      )
    );

    grid.append(card);
  }

  main.append(grid);
}

function renderModule(module) {
  title(module.title, module.subtitle);

  main.append(
    notice(module.interpretation),
    link("Scientific documentation", githubPath(module.documentation), "button")
  );

  const tabs = element("div", "", "tabs");
  const content = element("div");

  function changeTab(name) {
    renderEpoch++;
    content.replaceChildren();

    tabs.querySelectorAll("button").forEach(b => {
      b.classList.toggle("active", b.textContent === name);
    });

    if (name === "Overview") {
      content.append(element("h2", "Interactive evidence"));

      if (!module.charts.length) {
        content.append(element(
          "p",
          "This module is documented through numerical validation tables."
        ));
      }

      module.charts.forEach(spec => content.append(drawChart(spec)));

      const doc = element("section", "", "panel");
      content.append(element("h2", "Scientific interpretation"), doc);
      showDocumentation(module.documentation, doc);

    } else if (name === "Figures") {
      const grid = element("div", "", "figure-grid");

      module.figures.forEach(figure => grid.append(figureCard(figure)));

      content.append(
        module.figures.length ?
          grid :
          element("p", "This module contains numerical evidence tables.")
      );

    } else if (name === "Tables") {
      const listing = element("div", "", "table-list");
      const destination = element("section", "", "panel");

      for (const table of module.tables) {
        listing.append(button(
          `${table.name} — ${table.rows} rows`,
          () => showTable(table, destination)
        ));
      }

      content.append(listing, destination);

      if (module.tables.length) {
        showTable(module.tables[0], destination);
      }
    }
  }

  ["Overview", "Figures", "Tables"].forEach(name =>
    tabs.append(button(name, () => changeTab(name)))
  );

  main.append(tabs, content);
  changeTab("Overview");
}

function renderResources() {
  title("Methods and reproducibility", "Source documents and limitations");

  const container = element("div", "", "table-list");
  const documentPanel = element("section", "", "panel");

  inventory.documentation.forEach(path => {
    container.append(button(
      path.split("/").pop().replaceAll("_", " "),
      () => showDocumentation(path, documentPanel)
    ));
  });

  main.append(container, documentPanel);
  showDocumentation(inventory.documentation[0], documentPanel);
}

function route() {
  renderEpoch++;

  const key = location.hash.slice(1) || "overview";

  nav.querySelectorAll("a").forEach(a => {
    const active = a.getAttribute("href") === "#" + key;

    a.classList.toggle("active", active);

    if (active) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  });

  if (key === "overview") {
    renderOverview();
  } else if (key === "resources") {
    renderResources();
  } else {
    const module = inventory.modules.find(m => m.id === key);

    if (module) renderModule(module);
    else renderOverview();
  }

  window.scrollTo(0, 0);
}

async function initialise() {
  try {
    const response = await fetch("assets/inventory.json");

    if (!response.ok) throw new Error(`HTTP ${response.status}`);

    inventory = await response.json();

    nav.append(link("Research overview", "#overview"));

    inventory.modules.forEach(module =>
      nav.append(link(module.title, "#" + module.id))
    );

    nav.append(link("Methods and reproducibility", "#resources"));

    window.addEventListener("hashchange", route);

    document.getElementById("close-dialog")
      .addEventListener("click", () =>
        document.getElementById("figure-dialog").close()
      );

    route();

  } catch (error) {
    main.replaceChildren(
      element("h1", "Dashboard unavailable"),
      notice(error.message),
      element("p", "Serve the repository through the local dashboard server.")
    );
  }
}

initialise();
