# Reproduction guide

Use the repository root or the extracted research release. The checks run locally without network access. The reference environment is CPython 3.12.16 on Linux. The scripts use Python 3.10+ and the standard library only. There are no packages or solver versions to install. Leave the file bytes unchanged.

## Windows PowerShell

```powershell
py -3 -I -B verify.py
```

If Python is installed without the Windows launcher, substitute `python` for `py -3` after confirming its version.

## Linux or macOS

```sh
python3 -I -B verify.py
```

Append `--hashes-only` for a file integrity check alone. This checks every listed file against [SHA256SUMS](SHA256SUMS). A digest does not authenticate its own source.

## What to expect

The runner verifies the checksums, runs each script in a separate process, prints its output and requires an exact match to [expected.txt](expected.txt) after normalising platform line endings. On success it exits with status zero and prints `PASS. All four outputs match expected.txt.`

| Script | Evidence |
| --- | --- |
| [Saari5_Check.py](Saari5_Check.py) | Potential-based contraction, positive masses, separations, 15 variations and strict bounds on the degree-20 potential coefficient. |
| [Saari5_Direct.py](Saari5_Direct.py) | Pair-distance expansion through degree 22. A consistency check using the first script's interval type. |
| [PositionAudit.py](PositionAudit.py) | Second contraction from centred positions and variations using [box.json](box.json). Integer bounds are printed with denominator 10^145. |
| [NegativeTest.py](NegativeTest.py) | Compares both centres, then checks that a shifted centre fails both displacement tests in temporary copies. |

The runner explicitly adds the checked folder for the sibling import in Saari5_Direct.py. Invoking that script alone in isolated mode or with PYTHONSAFEPATH set can otherwise fail. The negative test needs write access to the operating system's temporary directory.

## Evidence and limits

The four original scripts ran before release packaging. Their recorded transcript is included unchanged. The publication pass checked file integrity without repeating the mathematical computations. No native Windows or macOS run, timing benchmark, proof-assistant check or human peer review is claimed. The separate review mentioned in [NOTICE.md](NOTICE.md) is unnecessary to run these checks.

To typeset the note separately, run `tectonic Saari5_Order22.tex` in a working copy. A build may fetch fonts and produce different PDF metadata. Keep it separate from the files checked by the manifest.
