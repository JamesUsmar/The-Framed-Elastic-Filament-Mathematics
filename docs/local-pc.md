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

## What the set-up of 17 December 2026 found

- Git for Windows converts line endings when it checks files out, unless told not to. That changed the bytes of the data files in the first clone, so that the hashes their records hold no longer matched. The repository's `.gitattributes` (`* -text`) now has every file checked out byte for byte, whatever git is set to.
- A folder that a session of the Claude desktop app creates under `%LOCALAPPDATA%` can be kept in a private copy that James's own terminal does not see. The environment was therefore made again from a terminal, so that it is in the real `%LOCALAPPDATA%`.
- The four Nimbus Sans files installed on the PC are byte for byte those of the Ubuntu package `fonts-urw-base35`, version 20200910-8, that the cloud uses, so the lettering is the same wherever a figure is made.
- The LaTeX on the PC could not run the build's compile step, which needs Perl. On 19 December 2026 James installed Strawberry Perl, in `C:\Tools\StrawberryPerl\`, and the build then passed on the PC: MiKTeX had every package the paper uses and is set to install a missing one by itself, and its own Poppler checked that every font is embedded. “Building the PDF”, below, gives the command.
- Blender keeps a path in a text field of fixed length and writes the whole field into the file, so a shorter path set over a longer one leaves the end of the longer one behind; and the file browser of Blender's start-up interface holds the user's folder, which on the PC is in OneDrive. The first final pictures made on the PC kept both in their Blender files. `figures/studio.py` now fills those fields to the end and clears them before it saves, reads the file back and stops the figure if any path of the machine is left, and a test looks for such a path in every Blender file of `figures/`.
- On Windows, Python's text mode ends each line with a carriage return before the line feed, and `.gitattributes` keeps those bytes as they are, so the records of the first final pictures made on the PC had them. The build now writes its JSON, its LaTeX and the figures' SVGs with line feeds alone on every system, and a test holds every text file of the repository to that, outside the frozen source and the build, but its tables (CSV), whose standard ends a row with a carriage return and a line feed.

## Building the PDF

In PowerShell, from any folder:

```
cd "C:\Users\james\OneDrive\CloudDocuments\AI Projects\The Framed Elastic Filament Mathematics\01 Repository"; attrib -r build; attrib -r build\* /s /d; & "$env:LOCALAPPDATA\filament-render\venv\Scripts\python.exe" -m filament build
```

It writes the PDF into `build\`, from the version of the paper that the clone holds, so the clone is first brought up to date (“Pull” in GitHub Desktop). On 19 December 2026 it took about 12 seconds. The two `attrib` commands clear the read-only flag that OneDrive sets on folders, which can stop the build from replacing its old files. The command names the environment's Python because the PC's default Python, 3.14, lacks three packages of `requirements.txt`: pytest, sympy and python-flint.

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

A final picture is 2000 pixels wide with 256 samples. On the processor each takes minutes; on the graphics card, asked for with `$env:FILAMENT_DEVICE = "GPU"` before the commands above, it is much quicker, and the figure's record names the card. Then the work is committed on a `claude/` branch and pushed, and a pull request is opened. The PDF is built from the pictures in the clone, on the PC or by a cloud session.

The processor is the default, so that a session that does not ask for the card renders as before. With `FILAMENT_DEVICE=GPU` the studio uses the graphics card alone, of the first kind that Blender finds among OptiX, CUDA, HIP, oneAPI and Metal, and stops if there is none. On 17 December 2026 Blender found the PC's NVIDIA card through OptiX and CUDA, and a draft rendered on it differed from the same draft rendered on the processor by 0.14 of a level in 255, on average. On 18 December 2026 the eighteen final pictures took 3.7 minutes in all on the card, 9 to 17 seconds each, and 3.6 minutes when they were made again that morning with the corrected lettering; rendered again on the same card from the same scenes, a picture differed from the one before by at most 11 levels in 255 in any pixel, and by about 0.001 of a level on average, so a final picture need not be the same to the byte from one render to the next.

A figure stops, and writes nothing, if its words touch a model or a line drawn over the picture: words stand in clear space, with no outline behind them (`docs/product-description.md`, clause F12). The message names the words; they are moved by the smallest step that clears them, and the draft is looked at again.

Blender keeps a backup, `.blend1`, when it saves over a file. None is kept in the repository (`test_no_stray_blender_backup_is_kept`).
