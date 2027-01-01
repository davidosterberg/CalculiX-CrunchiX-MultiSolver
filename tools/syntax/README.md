# Syntax highlighting for input decks

Highlighting of CalculiX Enhanced (`ccxe`) input decks (`.inp`), one folder for
each editor or format.

| Folder | Format | For |
|---|---|---|
| [`bat/`](bat/) | `.sublime-syntax` | [bat](https://github.com/sharkdp/bat); also the format of Sublime Text (not tested there) |
| [`vscode/`](vscode/) | TextMate grammar in an extension | VS Code, with folding of cards and steps |

## bat

On Linux and macOS, from this folder:

```bash
mkdir -p "$(bat --config-dir)/syntaxes"
cp bat/CalculiX.sublime-syntax "$(bat --config-dir)/syntaxes/"
bat cache --build
```

Then `bat model.inp`. For a deck with another extension: `bat -l inp model.inc`.

## VS Code

1. Open the command palette (Ctrl+Shift+P) and run
   **Developer: Install Extension from Location...**
2. Select the folder `tools/syntax/vscode`.
3. Reload the window.

The extension is used from that folder, so keep it there. If another extension
also claims `.inp`, choose the language `CalculiX` in the status bar.

A card folds down to its last data line, and a step down to the line before
`*END STEP`. Comments just before a card stay with that card. Blocks of comment
lines fold as well.

## What is highlighted

- Cards which `ccxe` reads, in any case and with or without blanks
  (`*NODE FILE` = `*NodeFile`). Other cards, such as `*PART` in an Abaqus deck,
  get another colour.
- Output labels, load labels and the settings of `*EXPERIMENTAL` and
  `*COMPATIBILITY`, each only below its own card. A misspelled one stays plain.
- The fields after the 16th on a line, where `ccxe` stops with an error.

The colours depend on the theme.

## Keeping it up to date

The names are lists in `bat/CalculiX.sublime-syntax`. Update them when one of
these changes:

| List | Source |
|---|---|
| Cards | `src/calinput.f`, `src/readinput.c` |
| Output labels | `src/noelfiles.f`, `src/nodeprints.f`, `src/elprints.f`, `src/sectionprints.f`, `src/contactprints.f`, `src/elvtus.f` |
| Load labels | `src/dloads.f`, `src/dfluxs.f`, `src/films.f`, `src/radiates.f` |
| Settings | `src/nonlingeo.c`, `src/memlog.c` |

The grammar for VS Code is generated from the same file. After a change, run this
in this folder (needs PyYAML):

```bash
python3 make_textmate.py
```

## Adding a format

Add a folder named after the editor or format, a row in the first table and a
section on how to install it. Follow the rules at the top of
[`bat/CalculiX.sublime-syntax`](bat/CalculiX.sublime-syntax), which are those of
the `ccxe` parser.
