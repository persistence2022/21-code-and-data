from pathlib import Path
import sys, subprocess
if __name__ == '__main__':
    for figure in (5,6):
        subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).with_name(f'Figure_{figure}.py'))],check=True)
