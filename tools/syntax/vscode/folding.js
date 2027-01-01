"use strict";

const COMMENT = /^\s*\*\*/;
const CARD = /^\s*\*(?!\*)/;
const STEP = /^\s*\*\s*STEP\s*(?:,|\*|$)/i;
const END_STEP = /^\s*\*\s*END\s*STEP/i;

/**
 * Folding ranges of an input deck, as {start, end, comment} with line numbers
 * from 0:
 *  - a card with its data lines; comments and blank lines just before the next
 *    card belong to that one
 *  - a step, up to the line before *END STEP
 *  - two or more comment lines in a row
 */
function foldingRanges(lineCount, lineAt) {
  const ranges = [];
  const add = (start, end, comment = false) => {
    if (start >= 0 && end > start) ranges.push({ start, end, comment });
  };
  let card = -1; // first line of the open card
  let step = -1; // first line of the open step
  let comment = -1; // first line of the open comment block
  let data = -1; // last line which is not a comment and not blank

  for (let i = 0; i < lineCount; i++) {
    const text = lineAt(i);
    if (COMMENT.test(text)) {
      if (comment < 0) comment = i;
      continue;
    }
    if (comment >= 0) {
      add(comment, i - 1, true);
      comment = -1;
    }
    if (CARD.test(text)) {
      add(card, data);
      card = i;
      if (STEP.test(text)) {
        add(step, data); // the last step had no *END STEP
        step = i;
        card = -1; // the step itself folds at this line
      } else if (END_STEP.test(text)) {
        add(step, i - 1);
        step = -1;
        card = -1;
      }
    }
    if (text.trim() !== "") data = i;
  }
  if (comment >= 0) add(comment, lineCount - 1, true);
  add(card, data);
  add(step, data);
  return ranges;
}

module.exports = { foldingRanges };
