# Immune Genomics Atlas — Research Explorer

An interactive browser-based interface for the published
inflammatory arthritis multi-omics research.

## Features

- Ten scientific research modules.
- 53 original PNG images, including the research architecture.
- 71 searchable and sortable numerical tables.
- Interactive charts derived from published numerical outputs.
- Figure enlargement and original file downloads.
- Scientific documentation and explicit interpretation limits.

## Run locally

From the repository root:

```bash
python3 dashboard/serve.py --port 8765
```

Open <http://127.0.0.1:8765/dashboard/> in a browser.

No Python packages, Node.js packages or external services
are required for normal dashboard execution.

The server binds to localhost and serves only explicitly
approved published assets. It does not expose raw datasets,
credentials, Git metadata or historical scratch directories.

## Rebuild the inventory

```bash
python3 dashboard/build_inventory.py
```

The inventory records original source paths, dimensions,
table schemas, SHA256 checksums and chart configurations.

## Validation

```bash
python3 -m unittest discover -s dashboard/tests -v
node --check dashboard/assets/app.js
```

These checks validate published file identity, HTTP asset
delivery, table inventories and access restrictions.
JavaScript syntax checking does not constitute browser
interaction testing.

## Scientific scope

The dashboard visualises previously published computational
research results. It does not fit new statistical models.

Candidate scores, regulatory associations and gene-level
findings are exploratory. Cross-study agreement does not
establish independent biological replication.

See [scientific results](../results/README.md) and
[reproducibility status](../reproducibility/REPRODUCTION_STATUS.md).

## Deployment

The frontend is compatible with static website hosting
when the approved results files are deployed alongside it.
GitHub Pages deployment is a separate configuration step.

## Static website export

```bash
SITE="$(mktemp -d)/iga-site"
python3 dashboard/build_site.py --output "$SITE"
```

The exported site contains only explicitly approved published
dashboard assets and scientific evidence. Raw data and private
local files are excluded.

## GitHub Pages deployment

The repository owner must first select GitHub Actions under
Settings → Pages → Build and deployment.

Run the **Deploy scientific research dashboard** workflow
from the Actions tab after reviewing the intended website
visibility and redistribution conditions.

The workflow publishes only the restricted static export.

A successful local export is not evidence of a successful
hosted deployment.

## Additional JavaScript validation

```bash
node dashboard/tests/test_tables.js
```

This test checks the JavaScript parser against all 71
published numerical table structures, including additional
quoted-field and line-ending fixtures.
