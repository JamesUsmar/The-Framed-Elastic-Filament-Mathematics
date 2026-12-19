# Working on the PC

Since 17 December 2026 the work of this paper lives in two places, by the author's choice. This repository holds everything that can be built and goes into GitHub, and is the source of truth. The author's PC holds the temporary working files, the intermediate products and the releases, in

```
C:\Users\james\OneDrive\CloudDocuments\AI Projects\The Framed Elastic Filament Mathematics
```

and every Blender render of a figure, draft or final, is made there. A session in the cloud writes and checks the scripts and the paper and renders no figure; a session on the PC renders and sends what it rendered to GitHub by a pull request.

## The folder

| Folder | What it holds |
| --- | --- |
| `01 Repository` | The clone of this repository, where figures are rendered on a `claude/` branch |
| `02 Working` | Temporary working files, which may be deleted |
| `03 Renders` | Drafts and test renders, with their logs, a folder for each day |
| `04 Builds` | PDFs and LaTeX built for reading |
| `05 Releases` | What was published for each released version |
| `06 Sources` | Copies of what the author supplied and of the works read |
| `07 Project` | Copies of the project's instructions, the house style and this page |

Blender's Python environment, Python 3.13 with the packages of `requirements-render.txt`, is kept outside OneDrive, in `%LOCALAPPDATA%\filament-render\venv`.

## Building the PDF

The PDF builds on the PC since 19 December 2026, with MiKTeX and Strawberry Perl, in about 12 seconds. `docs/local-pc.md` gives the command, which uses the environment's Python.

## Rendering

The figures' lettering is Nimbus Sans, which the PC needs installed for the current user. A draft is made with `FILAMENT_RENDER=draft` and goes to `build/drafts/`; a final picture, 2000 pixels wide with 256 samples, takes minutes on the processor, or much less on the graphics card with `FILAMENT_DEVICE=GPU`, and writes the picture, its Blender file, which keeps no path of the machine, and its record beside the script. A figure stops, and writes nothing, if its words touch a model or a line drawn over it: by the author's rule of 17 December 2026, words stand in clear space with no outline behind them. Then `python -m filament check` and `python -m pytest` run, and the work goes to GitHub by a pull request.

`docs/local-pc.md` in the repository gives the steps of the set-up and the commands in full.
