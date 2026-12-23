"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");

const source = fs.readFileSync(
  "dashboard/assets/app.js", "utf8"
);

const inventory = JSON.parse(
  fs.readFileSync(
    "dashboard/assets/inventory.json", "utf8"
  )
);

const context = {
  document: {
    getElementById: () => ({})
  }
};

vm.createContext(context);

// Load the parser and application functions without
// initiating the browser-specific rendering process.
vm.runInContext(
  source.replace(/initialise\(\);\s*$/, ""),
  context
);

const parseTSV = context.parseTSV;

assert.equal(typeof parseTSV, "function");

let count = 0;

for (const module of inventory.modules) {
  for (const table of module.tables) {
    const text = fs.readFileSync(table.path, "utf8");
    const rows = parseTSV(text);

    assert.equal(rows.length - 1, table.rows, table.path);

    assert.equal(
      JSON.stringify(rows[0]),
      JSON.stringify(table.columns),
      table.path
    );

    for (const row of rows) {
      assert.equal(row.length, table.columns.length);
    }

    count++;
  }
}

assert.equal(count, 71);

assert.equal(
  JSON.stringify(
    parseTSV('name\tvalue\n"a\tb"\t"c""d"\n')
  ),
  JSON.stringify([
    ["name", "value"],
    ["a\tb", 'c"d']
  ])
);

assert.equal(
  JSON.stringify(
    parseTSV("a\tb\r\n1\t2\r\n")
  ),
  JSON.stringify([["a", "b"], ["1", "2"]])
);

console.log("PASS: All 71 published TSV structures");
console.log("PASS: Quoted-field and CRLF parsing");
