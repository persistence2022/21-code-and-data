# Computing environment

Use separate Windows environments for the solver and for editable drawings. The two requirements files list the direct dependencies. [Dependencies.csv](Dependencies.csv) also identifies indirect packages, their roles and licence information. The reference calculations used 64-bit CPython. The environment command compares the selected interpreters, direct dependency identities, applications and fonts with the reference fingerprints in [environment.csv](environment.csv).

## Local setup

Open PowerShell in the directory containing this guide. Start from a 64-bit CPython interpreter on the search path. Use separate virtual environments in a writable directory outside the four supplied folders. The commands below put them next to the parent of this directory. Select another short, writable parent if needed.

```powershell
$base = Split-Path -Parent (Split-Path -Parent (Get-Location).Path)
$envRoot = Join-Path $base ('RotorEnv_' + [guid]::NewGuid().ToString('N').Substring(0,8))
$solver = Join-Path $envRoot 'numerical'
$office = Join-Path $envRoot 'office'
python -m venv $solver
if ($LASTEXITCODE) { throw 'Numerical environment creation failed' }
python -m venv $office
if ($LASTEXITCODE) { throw 'Drawing environment creation failed' }
$env:NUMERICAL_PYTHON = Join-Path $solver 'Scripts\python.exe'
$env:OFFICE_PYTHON = Join-Path $office 'Scripts\python.exe'
& $env:NUMERICAL_PYTHON -m pip install -r requirements.txt
if ($LASTEXITCODE) { throw 'Check numerical requirements' }
& $env:OFFICE_PYTHON -m pip install -r requirements-office.txt
if ($LASTEXITCODE) { throw 'Check drawing requirements' }
& $env:NUMERICAL_PYTHON -m pip check
if ($LASTEXITCODE) { throw 'Check numerical dependencies' }
& $env:OFFICE_PYTHON -m pip check
if ($LASTEXITCODE) { throw 'Check drawing dependencies' }
```

Return to the [entry point and examples](README.md#commands) in the same shell. Run the evidence and audit tasks before launching the calculations. The artwork task uses Windows graphics services and Times New Roman. The calculations with native components use MATLAB, including the beam and tower tests. Set `MATLAB_EXE` to the absolute path of the licensed MATLAB executable. Desktop Microsoft PowerPoint for Windows is required to regenerate the native diagrams and graphical abstract. The numerical comparisons use the separate tests and tolerances in the [calculation guide](Reproduction.md).

## Software notices

Obtain Python and its packages from their distributors. Each package is subject to its own license, including additional notices for bundled libraries. For a package file list, use `python -m pip show -f` followed by the distribution name in the relevant environment. In particular, pywin32 provides separate notices for its components. PyMuPDF offers [AGPL or commercial terms](https://pymupdf.readthedocs.io/en/latest/about.html#license-and-copyright). Consult the license files in the installed distributions for exact terms. Obtain MATLAB, Microsoft Office and the fonts through the appropriate licensed installations. These programs, package binaries and fonts are not distributed as software with the study.
