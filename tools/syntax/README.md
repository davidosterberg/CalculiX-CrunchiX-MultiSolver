# Syntax highlighting for input decks

Highlighting of CalculiX Enhanced (`ccxe`) input decks (`.inp`), one folder for
each editor or format.

| Folder | Format | For |
|---|---|---|
| [`bat/`](bat/) | `.sublime-syntax` | [bat](https://github.com/sharkdp/bat); also the format of Sublime Text (not tested there) |

## bat

On Linux and macOS, from this folder:

```bash
mkdir -p "$(bat --config-dir)/syntaxes"
cp bat/CalculiX.sublime-syntax "$(bat --config-dir)/syntaxes/"
bat cache --build
```

Then `bat model.inp`. For a deck with another extension: `bat -l inp model.inc`.

## What is highlighted

- Cards which `ccxe` reads, in any case and with or without blanks
  (`*NODE FILE` = `*NodeFile`). Other cards, such as `*PART` in an Abaqus deck,
  get another colour.
- Output labels, load labels and the settings of `*EXPERIMENTAL` and
  `*COMPATIBILITY`, each only below its own card. A misspelled one stays plain.
- The fields after the 16th on a line, where `ccxe` stops with an error.

The colours depend on the theme.

## Keeping it up to date

The names are lists in the syntax file. Update them when one of these changes:

| List | Source |
|---|---|
| Cards | `src/calinput.f`, `src/readinput.c` |
| Output labels | `src/noelfiles.f`, `src/nodeprints.f`, `src/elprints.f`, `src/sectionprints.f`, `src/contactprints.f`, `src/elvtus.f` |
| Load labels | `src/dloads.f`, `src/dfluxs.f`, `src/films.f`, `src/radiates.f` |
| Settings | `src/nonlingeo.c`, `src/memlog.c` |

## Adding a format

Add a folder named after the editor or format, a row in the first table and a
section on how to install it. Follow the rules at the top of
[`bat/CalculiX.sublime-syntax`](bat/CalculiX.sublime-syntax), which are those of
the `ccxe` parser.
