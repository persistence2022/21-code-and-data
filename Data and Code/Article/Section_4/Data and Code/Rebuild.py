from pathlib import Path
import sys, subprocess
if __name__ == '__main__':
    for figure in (7,8,9):
        subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).with_name(f'Figure_{figure}.py'))],check=True)
    subprocess.run([sys.executable,'-B','-X','utf8',str(Path(__file__).with_name('Tables.py'))],check=True)
