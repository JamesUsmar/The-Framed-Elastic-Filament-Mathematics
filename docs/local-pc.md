# Working on James's PC

On 17 December 2026 James set where the work of this paper lives. Everything that can be built and goes into GitHub is in this repository. His PC holds the temporary working files, the intermediate products and the releases, in

```
C:\Users\james\OneDrive\CloudDocuments\AI Projects\The Framed Elastic Filament Mathematics
```

and every Blender render of a figure, draft or final, is made there (“Use Blender on the local PC for ALL rendering (re)work”). A cloud session writes and checks the scripts and the paper and renders no figure; a session on the PC renders, and sends what it rendered to GitHub by a pull request. `docs/product-description.md` (clause F11) records the rule.

## The folder

The layout below is Claude's proposal of 17 December 2026; James may rename or move any of it, and this page then changes with it.

| Folder | What it holds | How long it is kept |
| --- | --- | --- |
| `01 Repository` | The clone of this repository. Figures are rendered here, on a `claude/` branch, and reach GitHub by a pull request | As long as work goes on; GitHub has everything in it that matters |
| `02 Working` | Temporary working files: scratch, downloads and the notes of a session | Anything here may be deleted |
| `03 Renders` | Drafts and test renders, with their logs, in a folder for each day, such as `2026-12-17 first draft` | Until the figures they test are final |
| `04 Builds` | PDFs and LaTeX built for reading, in a folder for each day or commit | Intermediate; the newest is enough |
| `05 Releases` | A folder for each released version, holding what was published: the PDF, the LaTeX, the figures and their checksums | Kept |
| `06 Sources` | Copies of what James supplied and of the works read, for reference. The repository's `source/2026-12-10/` stays the frozen copy of the text of 10 December 2026 | Kept |
| `07 Project` | Copies of the project's instructions, this page and the house style, from `docs/` | Refreshed when they change |
| `README.txt` | What each folder is for | |

Outside OneDrive, in `%LOCALAPPDATA%\filament-render\venv`, is the Python environment that renders: Python 3.13 with the packages of `requirements-render.txt`. Blender's module is about a gigabyte of small files that belong to this machine, so it is not synchronised.

In File Explorer, “Always keep on this device” on the project's folder stops OneDrive from turning the clone's files into online-only placeholders, which git cannot read.

## Setting up, once

A Remote Control session started in the folder that the Claude desktop app serves does these steps and asks before installing anything. On 17 December 2026 the app serves `C:\Users\james\OneDrive\CloudDocuments\AI Projects`, so a session started there works only inside this project's folder.

1. Python 3.13, which Blender's module needs: `py -3.13 --version`. If it is missing, James installs it from python.org, or with `winget install Python.Python.3.13`.
2. Git, signed in to GitHub: `git --version`.
3. Nimbus Sans, the lettering of the figures, without which every figure's script stops: the four Nimbus Sans faces of the URW base35 fonts (`NimbusSans-Regular.otf`, `-Bold`, `-Italic` and `-BoldItalic`, from github.com/ArtifexSoftware/urw-base35-fonts), installed for the current user, which needs no administrator rights.
4. The clone, from the project's folder: `git clone https://github.com/JamesUsmar/The-Framed-Elastic-Filament-Mathematics "01 Repository"`.
5. The environment: `py -3.13 -m venv $env:LOCALAPPDATA\filament-render\venv`, then, in the clone, `& $env:LOCALAPPDATA\filament-render\venv\Scripts\python.exe -m pip install -r requirements-render.txt`.
6. A first draft, as a test: in the clone, `$env:FILAMENT_RENDER = "draft"` and then the environment's `python.exe figures\fig03_five_costs.py`, which writes `build\drafts\fig03_five_costs.jpg` and nothing else. It is copied into `03 Renders`.

## Rendering

The commands are those of the README, run with the environment's Python in the clone (PowerShell):

```
$py = "$env:LOCALAPPDATA\filament-render\venv\Scripts\python.exe"
$env:FILAMENT_RENDER = "draft"; & $py figures\fig08_circular_equilibria.py      # a quick small draft, in build\drafts\
Remove-Item Env:FILAMENT_RENDER; & $py -m filament figures --only fig08           # the final picture, its .blend and its record
& $py -m filament figures --rendered                                              # every figure, the rendered ones too
& $py -m filament check                                                           # the figures are up to date
& $py -m pytest                                                                   # the tests; the PDF's is skipped without LaTeX
```

A final picture is 2000 pixels wide with 256 samples, path traced on the processor; each takes minutes. Then the work is committed on a `claude/` branch and pushed, and a pull request is opened. The PDF is built from the pushed pictures by a session that has LaTeX, in the cloud or on the PC; the PC needs LaTeX only to build the PDF itself.

The studio renders on the processor because `figures/studio.py` sets it so. A graphics card would be much quicker. Letting the studio use one changes `figures/studio.py`, whose hash every rendered figure's record holds, so all eighteen go out of date at once; that change is made together with rendering all eighteen again on the PC, in one pull request.

Blender keeps a backup, `.blend1`, when it saves over a file. None is kept in the repository (`test_no_stray_blender_backup_is_kept`).
