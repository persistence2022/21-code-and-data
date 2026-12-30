import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SOURCE=ROOT/'numerical'
NUMERICAL=Path(os.environ.get('CABLE_ANALYSIS_TREE',SOURCE)).resolve(strict=True)
OBS=Path(os.environ.get('CABLE_CONTROLS',ROOT/'observations')).resolve()
