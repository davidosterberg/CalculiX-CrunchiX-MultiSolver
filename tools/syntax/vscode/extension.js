"use strict";

const vscode = require("vscode");
const { foldingRanges } = require("./folding");

function activate(context) {
  context.subscriptions.push(
    vscode.languages.registerFoldingRangeProvider("calculix", {
      provideFoldingRanges(document) {
        return foldingRanges(document.lineCount, (i) => document.lineAt(i).text).map(
          (r) =>
            new vscode.FoldingRange(
              r.start,
              r.end,
              r.comment ? vscode.FoldingRangeKind.Comment : undefined
            )
        );
      },
    })
  );
}

module.exports = { activate };
