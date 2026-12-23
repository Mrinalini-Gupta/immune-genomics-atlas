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


// Render scientific documentation without injecting raw HTML.
// Relative source links resolve to the original GitHub files.

function documentationURL(target, path) {

  target = target.trim();

  try {

    if (target.startsWith("#")) {
      return githubPath(path) + target;
    }

    const base = githubPath(path);
    const resolved = new URL(target, base);

    if (["https:", "http:"].includes(resolved.protocol)) {
      return resolved.href;
    }

  } catch (_) {}

  return null;
}

function inlineMarkdown(node, text, path) {

  const pattern =
    /(!?\[[^\]]*\]\([^)]+\)|`[^`]+`|\*\*[^*]+\*\*|<https?:\/\/[^>]+>|\*[^*]+\*)/g;

  let last = 0;

  for (const match of text.matchAll(pattern)) {

    node.append(
      document.createTextNode(
        text.slice(last, match.index)
      )
    );

    const token = match[0];

    if (token.startsWith("`")) {

      node.append(
        element("code", token.slice(1, -1))
      );

    } else if (token.startsWith("**")) {

      node.append(
        element("strong", token.slice(2, -2))
      );

    } else if (token.startsWith("*")) {

      node.append(
        element("em", token.slice(1, -1))
      );

    } else if (token.startsWith("<http")) {

      const url = token.slice(1, -1);
      const href = documentationURL(url, path);

      node.append(
        href ? link(url, href) :
        document.createTextNode(token)
      );

    } else {

      const parts = token.match(
        /^(!?)\[([^\]]*)\]\(([^)]+)\)$/
      );

      if (parts) {

        const href = documentationURL(parts[3], path);

        const label = parts[1] ?
          "View figure: " + parts[2] :
          parts[2];

        if (href) {

          const anchor = link(label, href);

          anchor.target = "_blank";
          anchor.rel = "noopener noreferrer";

          node.append(anchor);

        } else {

          node.append(
            document.createTextNode(label)
          );

        }
      }
    }

    last = match.index + token.length;
  }

  node.append(
    document.createTextNode(text.slice(last))
  );

  return node;
}

function markdownNode(tag, text, path, className = "") {

  return inlineMarkdown(
    element(tag, "", className),
    text,
    path
  );
}

function splitMarkdownRow(line) {

  return line.trim()
    .replace(/^\|/, "")
    .replace(/\|$/, "")
    .split(/(?<!\\)\|/)
    .map(cell => cell.trim().replace(/\\\|/g, "|"));
}

function markdownTable(lines, path) {

  const wrap = element("div", "", "document-table-wrap");

  const table = element("table", "", "document-table");
  const head = element("thead");
  const body = element("tbody");
  const header = element("tr");

  splitMarkdownRow(lines[0]).forEach(cell => {

    const th = markdownNode("th", cell, path);
    th.scope = "col";
    header.append(th);

  });

  head.append(header);

  for (const line of lines.slice(2)) {

    const row = element("tr");

    splitMarkdownRow(line).forEach(cell =>
      row.append(markdownNode("td", cell, path))
    );

    body.append(row);
  }

  table.append(head, body);
  wrap.append(table);

  return wrap;
}

function isMarkdownTable(lines, index) {

  return (
    lines[index].includes("|") &&
    index + 1 < lines.length &&
    /^\s*\|?[\s:|-]+\|?\s*$/.test(lines[index + 1]) &&
    lines[index + 1].includes("---")
  );
}

function renderMarkdown(text, path) {

  const article = element("article", "", "research-document");

  const lines = text.replace(/\r\n?/g, "\n").split("\n");

  let destination = article;
  let i = 0;
  let sectionCount = 0;
  let paragraph = [];

  function flushParagraph() {

    if (paragraph.length) {

      destination.append(
        markdownNode(
          "p", paragraph.join(" "), path
        )
      );

      paragraph = [];
    }
  }

  while (i < lines.length) {

    const line = lines[i];
    const trimmed = line.trim();

    if (!trimmed) {

      flushParagraph();
      i++;
      continue;
    }

    // Fenced source code.

    if (/^```/.test(trimmed)) {

      flushParagraph();

      const language = trimmed.slice(3).split(/\s/)[0];
      const code = [];

      i++;

      while (
        i < lines.length &&
        !/^```/.test(lines[i].trim())
      ) {
        code.push(lines[i++]);
      }

      if (i < lines.length) i++;

      const block = element("div", "", "document-code");

      block.append(
        element("span", language || "Code", "code-label")
      );

      const pre = element("pre");
      pre.append(element("code", code.join("\n")));

      block.append(pre);
      destination.append(block);

      continue;
    }

    // Section headings. Keep the first section open.

    const heading = trimmed.match(/^(#{1,6})\s+(.+)$/);

    if (heading) {

      flushParagraph();

      const level = heading[1].length;
      const label = heading[2];

      if (level === 1) {

        article.append(
          markdownNode("h2", label, path, "document-title")
        );

        destination = article;

      } else if (level === 2) {

        const section = element(
          "details", "", "document-section"
        );

        section.open =
          sectionCount === 0 ||
          /^(research question|results|principal findings|scientific findings)$/i
            .test(label.trim());
        sectionCount++;

        const summary = markdownNode(
          "summary", label, path
        );

        const content = element(
          "div", "", "document-section-body"
        );

        section.append(summary, content);
        article.append(section);

        destination = content;

      } else {

        destination.append(
          markdownNode(
            "h" + Math.min(level, 5), label, path
          )
        );
      }

      i++;
      continue;
    }

    // Proper accessible tables.

    if (isMarkdownTable(lines, i)) {

      flushParagraph();

      const tableLines = [lines[i], lines[i + 1]];

      i += 2;

      while (
        i < lines.length &&
        lines[i].trim() &&
        lines[i].includes("|")
      ) {

        tableLines.push(lines[i++]);
      }

      destination.append(
        markdownTable(tableLines, path)
      );

      continue;
    }

    // Ordered and unordered lists.

    const listMatch = trimmed.match(
      /^([-*+]|\d+\.)\s+(.+)$/
    );

    if (listMatch) {

      flushParagraph();

      const ordered = /^\d+\./.test(listMatch[1]);

      const list = element(ordered ? "ol" : "ul");

      while (i < lines.length) {

        const item = lines[i].trim().match(
          /^([-*+]|\d+\.)\s+(.+)$/
        );

        if (!item) break;

        if (/^\d+\./.test(item[1]) !== ordered) break;

        let value = item[2];

        i++;

        while (
          i < lines.length &&
          /^\s{2,}\S/.test(lines[i]) &&
          !/^\s*([-*+]|\d+\.)\s+/.test(lines[i])
        ) {
          value += " " + lines[i++].trim();
        }

        list.append(
          markdownNode("li", value, path)
        );
      }

      destination.append(list);
      continue;
    }

    // Scientific notes and interpretation warnings.

    if (/^>\s?/.test(trimmed)) {

      flushParagraph();

      const notes = [];

      while (
        i < lines.length &&
        /^>\s?/.test(lines[i].trim())
      ) {
        notes.push(
          lines[i++].trim().replace(/^>\s?/, "")
        );
      }

      destination.append(
        markdownNode(
          "blockquote",
          notes.join(" "),
          path
        )
      );

      continue;
    }

    if (/^(-{3,}|\*{3,})$/.test(trimmed)) {

      flushParagraph();
      destination.append(element("hr"));

      i++;
      continue;
    }

    paragraph.push(trimmed);
    i++;
  }

  flushParagraph();

  return article;
}

async function showDocumentation(path, destination) {

  const request = Symbol("documentation");
  destination.documentationRequest = request;

  const current = () =>
    destination.documentationRequest === request;

  destination.classList.add("documentation-panel");

  destination.replaceChildren(
    element("p", "Loading scientific documentation…", "muted")
  );

  try {

    const response = await fetch(localPath(path));

    if (!response.ok) {
      throw new Error(`HTTP ${response.status}`);
    }

    const text = await response.text();

    if (!current()) return;

    const article = renderMarkdown(text, path);

    const toolbar = element("div", "", "document-toolbar");

    const toggle = button(
      "Expand all sections",
      () => {

        const sections = [
          ...article.querySelectorAll("details")
        ];

        const shouldOpen = sections.some(s => !s.open);

        sections.forEach(s => {
          s.open = shouldOpen;
        });

        toggle.textContent = shouldOpen ?
          "Collapse all sections" :
          "Expand all sections";

      }
    );

    toolbar.append(
      toggle,
      link(
        "Original document on GitHub ↗",
        githubPath(path),
        "button"
      )
    );

    destination.replaceChildren(toolbar, article);

  } catch (error) {

    if (!current()) return;

    destination.replaceChildren(
      notice("Unable to load documentation: " + error.message),
      link("Open original document", githubPath(path), "button")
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

      const details = element(
        "details", "", "interpretation-disclosure"
      );

      details.append(
        element("summary", "Scientific interpretation and methods")
      );

      const doc = element("section", "", "panel");
      details.append(doc);
      content.append(details);

      details.addEventListener("toggle", () => {

        if (details.open && !details.loaded) {

          details.loaded = true;
          showDocumentation(module.documentation, doc);

        }
      });

    } else if (name === "Figures") {
      const grid = element("div", "", "figure-grid");

      module.figures.forEach(figure => grid.append(figureCard(figure)));

      content.append(
        module.figures.length ?
          grid :
          element("p", "This module contains numerical evidence tables.")
      );


} else if (name === "Tables") {

      const controls = element(
        "section", "", "resource-selector"
      );

      const destination = element(
        "section", "", "panel"
      );

      const label = element("label", "Select numerical evidence");
      label.htmlFor = "scientific-table";

      const selector = element("select");
      selector.id = "scientific-table";

      module.tables.forEach((table, index) => {

        const name = table.name
          .replace(/\.tsv$/, "")
          .replaceAll("_", " ");

        const option = element(
          "option", `${name} · ${table.rows} rows`
        );

        option.value = String(index);
        selector.append(option);
      });

      selector.addEventListener("change", () => {

        const index = Number(selector.value);

        showTable(module.tables[index], destination);
      });

      if (module.tables.length) {

        controls.append(label, selector);
        content.append(controls, destination);

        showTable(module.tables[0], destination);

      } else {

        content.append(
          element("p", "No numerical tables in this module.")
        );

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

  title(
    "Methods and reproducibility",
    "Scientific methods, source documentation and validation boundaries."
  );

  const controls = element(
    "section", "", "resource-selector"
  );

  const documentPanel = element(
    "section", "", "panel documentation-panel"
  );

  const labels = {
    "ANALYSIS_GUIDE.md": "Scientific analysis guide",
    "DATA_SOURCES.md": "Research data sources",
    "METHOD_REFERENCES.md": "Statistical method references",
    "FINAL_PUBLICATION_REVIEW.md": "Scientific publication review",
    "REPRODUCTION_STATUS.md": "Reproducibility status",
    "THIRD_PARTY_NOTICES.md": "Data attribution and notices"
  };

  const label = element(
    "label", "Research documentation"
  );

  label.htmlFor = "resource-document";

  const selector = element("select");
  selector.id = "resource-document";

  inventory.documentation.forEach(path => {

    const filename = path.split("/").pop();

    const title = labels[filename] ||
      (filename === "README.md" ?
        "Reproducibility overview" :
        filename.replace(/\.md$/, "").replaceAll("_", " "));

    const option = element("option", title);
    option.value = path;

    selector.append(option);
  });

  selector.addEventListener("change", () => {

    showDocumentation(
      selector.value, documentPanel
    );
  });

  controls.append(label, selector);

  main.append(controls, documentPanel);

  if (inventory.documentation.length) {

    showDocumentation(
      inventory.documentation[0], documentPanel
    );
  }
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



// IGA FINAL PRESENTATION LAYER

const friendlyLabels = {

  method: "Method",
  threshold: "Effect threshold",
  minimum_log2FC: "Minimum log2 fold change",
  family_size: "Test family size",
  family_records: "Family records",
  tested_features: "Tested features",
  tested_genes: "Tested genes",
  available: "Evaluable",
  unavailable: "Unavailable",
  discoveries: "Discoveries",
  discovery_fraction_all: "Discovery fraction (all)",
  discovery_fraction_available: "Discovery fraction (evaluable)",
  discovery_Jaccard: "Discovery Jaccard",
  effect_spearman: "Effect Spearman correlation",
  BH_FDR: "BH-adjusted FDR",
  local_FDR: "Local FDR",
  pooled_FDR: "Pooled FDR",
  pvalue: "P-value",
  exact_permutation_pvalue: "Exact permutation p-value",
  log2FC: "Log2 fold change",
  gene_id: "Gene ID",
  gene_symbol: "Gene symbol",
  RA_samples: "RA samples",
  PsA_samples: "PsA samples",
  spearman_rho: "Spearman correlation",
  RA_minus_PsA_difference_pp: "RA − PsA difference (pp)"

};

function readableLabel(value) {

  if (friendlyLabels[value]) {
    return friendlyLabels[value];
  }

  const cleaned = value.replaceAll("_", " ");

  return cleaned.charAt(0).toUpperCase() +
    cleaned.slice(1);
}

function displayScientificNumber(raw, field) {

  const value = raw.trim();

  // Do not convert identifiers or missing-value markers.

  if (
    /(?:^id$|_id$|symbol|chromosome|position|accession|barcode)/i
      .test(field)
  ) {
    return raw;
  }

  if (
    !/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i
      .test(value)
  ) {
    return raw;
  }

  const number = Number(value);

  if (!Number.isFinite(number)) {
    return raw;
  }

  // Preserve underflowed positive probabilities as text.
  if (number === 0 && !/^[+-]?0(?:\.0+)?(?:e[+-]?\d+)?$/i.test(value)) {
    return raw;
  }

  if (Number.isInteger(number) && Number.isSafeInteger(number)) {

    return number.toLocaleString("en-GB");

  }

  const absolute = Math.abs(number);

  if (absolute > 0 && absolute < 0.001) {

    return number.toExponential(3);

  }

  if (absolute >= 1000000) {

    return number.toExponential(4);

  }

  return Number(number.toPrecision(5)).toString();

}

function enhanceEvidenceTables(root) {

  root.querySelectorAll("table").forEach(table => {

    if (table.classList.contains("document-table")) return;

    const headings = Array.from(
      table.querySelectorAll("thead th")
    );

    if (!headings.length) return;

    const fields = headings.map(th => {

      const label = th.querySelector("button") || th;

      const raw = th.dataset.originalHeading ||
        label.textContent.trim();

      th.dataset.originalHeading = raw;

      const next = readableLabel(raw);

      if (label.textContent !== next) {
        label.textContent = next;
      }

      label.title = raw;

      return raw;

    });

    table.querySelectorAll("tbody tr").forEach(row => {

      Array.from(row.cells).forEach((cell, index) => {

        const raw = cell.dataset.originalValue ??
          cell.textContent;

        cell.dataset.originalValue = raw;

        const formatted = displayScientificNumber(
          raw, fields[index] || ""
        );

        if (raw !== formatted) {

          cell.title = raw;

          cell.classList.add("formatted-number");

          if (cell.textContent !== formatted) {
            cell.textContent = formatted;
          }

        }

      });

    });

    const parent = table.parentElement;

    if (
      parent &&
      !parent.previousElementSibling?.classList
        .contains("precision-note")
    ) {

      const note = document.createElement("p");

      note.className = "precision-note";

      note.textContent =
        "Values are formatted for readability. " +
        "Hover over formatted cells for original values; " +
        "TSV downloads retain source precision.";

      parent.before(note);

    }

  });

}

const figureNames = {

  H01: "Formal minimum-effect inference",
  H02: "Cross-method discovery agreement",
  H03: "Observed versus formal effect thresholds",
  H05: "Historical bulk MA analysis",
  H06: "Extreme effects and expression sparsity",
  H07: "Uncertainty of extreme effects",
  H08: "DESeq2 test availability",
  H09: "Cohort and covariate balance",
  H11: "Abundance-stratified discoveries",
  H12: "Early and established RA concordance",
  H13: "Direct disease-stage evidence",
  H14: "Secondary contrast discovery summary",
  H15: "Formal bulk differential-expression evidence",
  A01: "Population abundance differences",
  A02: "Exact permutation distributions",
  A03: "Differential abundance probabilities",
  G01: "Quasi-likelihood effect concordance",
  G02: "Quasi-likelihood probability concordance",
  G03: "Model implementation sensitivity",
  G04: "Formal minimum-effect expression inference",
  G05: "Numerical failure diagnostics",
  T02: "TMEM196 model-specific evidence",
  I01: "Genome-wide association landscape",
  I02: "Association landscape excluding MHC",
  I03: "Reconstructed Wald association landscape",
  I04: "Wald associations excluding MHC",
  I05: "Genome-wide probability calibration",
  I06: "Central-range probability calibration",
  I07: "Reported and reconstructed probability agreement",
  I08: "Genomic inflation sensitivity",
  I09: "Central-range association landscape",
  I10: "Candidate evidence coverage",
  I11: "Candidate overlap under evidence ablation",
  I12: "Candidate rank concordance",
  I13: "Genetic evidence rank displacement",
  I14: "Candidate rank robustness",
  C01: "Cross-study gene concordance",
  C02: "Cross-study pathway concordance",
  R01: "Regulatory direction robustness",
  R02: "Multi-omics evidence coverage",
  S01: "Atlas annotation profile counts",
  S02: "Annotation uncertainty across populations",
  E01: "Pathway redundancy reduction",
  E03: "Pathway method comparison"

};

function enhanceFigures(root) {

  root.querySelectorAll(".figure-card").forEach(card => {

    const heading = card.querySelector("h3");

    if (!heading || heading.dataset.originalTitle) return;

    const original = heading.textContent.trim();

    heading.dataset.originalTitle = original;
    heading.title = original;

    const match = original.match(/^([A-Z]\d{2})\b/);

    if (match && figureNames[match[1]]) {

      heading.textContent = figureNames[match[1]];

    } else {

      heading.textContent = original.replaceAll("_", " ");

    }

  });

}

function enhanceHome(root) {

  const heading = root.querySelector("h1");

  if (
    !heading ||
    heading.textContent.trim() !== "Immune Genomics Atlas"
  ) {
    return;
  }

  if (root.querySelector(".scientific-home-intro")) return;

  const intro = document.createElement("section");

  intro.className = "scientific-home-intro";

  const eyebrow = document.createElement("div");

  eyebrow.className = "research-eyebrow";

  eyebrow.textContent = "INTEGRATED MULTI-OMICS RESEARCH";

  const headline = document.createElement("h2");

  headline.textContent =
    "Understanding the molecular landscape of inflammatory arthritis";

  const description = document.createElement("p");

  description.textContent =
    "An exploratory investigation integrating bulk transcriptomics, " +
    "single-cell genomics, statistical genetics and regulatory evidence.";

  intro.append(eyebrow, headline, description);

  const originalMetrics = root.querySelector(".metrics");

  const scientificMetrics = document.createElement("div");

  scientificMetrics.className = "research-metrics";

  const values = [

    ["190,846", "Single-cell profiles"],
    ["13.3M", "Eligible autosomal GWAS records"],
    ["20,177", "Bulk analytical features"],
    ["458", "Exploratory candidate genes"]

  ];

  values.forEach(([number, label]) => {

    const card = document.createElement("div");

    card.className = "research-metric";

    const value = document.createElement("strong");

    value.textContent = number;

    const caption = document.createElement("span");

    caption.textContent = label;

    card.append(value, caption);
    scientificMetrics.append(card);

  });

  const findings = document.createElement("section");

  findings.className = "research-findings";

  const title = document.createElement("h2");

  title.textContent = "Key scientific findings";

  findings.append(title);

  const summaries = [

    [
      "Transcriptomic evidence",
      "Extensive bulk differential-expression evidence, " +
      "with discovery counts dependent on the method and effect threshold."
    ],

    [
      "Cellular heterogeneity",
      "No primary RA versus PsA abundance comparison survives " +
      "BH adjustment at the 5% level."
    ],

    [
      "Genetic architecture",
      "Genome-wide significant association records are strongly " +
      "concentrated within the MHC region."
    ],

    [
      "Integrated evidence",
      "Candidate priorities are sensitive to evidence selection " +
      "and weighting and are not validated therapeutic targets."
    ]

  ];

  summaries.forEach(([name, description]) => {

    const item = document.createElement("div");

    item.className = "research-finding";

    const label = document.createElement("h3");

    label.textContent = name;

    const text = document.createElement("p");

    text.textContent = description;

    item.append(label, text);

    findings.append(item);

  });

  if (originalMetrics) {

    originalMetrics.before(
      intro, scientificMetrics, findings
    );

    originalMetrics.classList.add("resource-counts");

  } else {

    heading.after(
      intro, scientificMetrics, findings
    );

  }

  // Preserve original architecture and download controls,
  // but remove the diagram from the default reading flow.

  const architectureHeading = Array.from(
    root.querySelectorAll("h2")
  ).find(
    h => h.textContent.trim() === "Research architecture"
  );

  if (architectureHeading) {

    const panel = architectureHeading.closest(".panel");

    if (panel) {

      const disclosure = document.createElement("details");

      disclosure.className = "architecture-disclosure";

      const summary = document.createElement("summary");

      summary.textContent = "Explore the research architecture";

      panel.before(disclosure);

      disclosure.append(summary, panel);

      panel.classList.add("architecture-content");

      architectureHeading.hidden = true;

      root.append(disclosure);

    }

  }

}

function polishDashboard() {

  const root = document.querySelector("main");

  if (!root) return;

  enhanceHome(root);
  enhanceFigures(root);
  enhanceEvidenceTables(root);

}

// Observe application rendering and table page changes.
// Disconnect during enhancement to avoid recursive updates.

if (typeof MutationObserver !== "undefined") {

  const presentationRoot = document.querySelector("main");

  if (presentationRoot) {

    const observer = new MutationObserver(() => {

      observer.disconnect();

      try {

        polishDashboard();

      } finally {

        observer.observe(presentationRoot, {
          childList: true,
          subtree: true
        });

      }

    });

    polishDashboard();

    observer.observe(presentationRoot, {
      childList: true,
      subtree: true
    });

  }

}


initialise();
