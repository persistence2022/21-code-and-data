from pathlib import Path
import os
import sys
import subprocess


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without optimization to enable all checks.")
    env = dict(os.environ)
    for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        env[key] = "1"
    for name in ["Receptances", "Peak_bounds", "Figure_10", "Figure_11", "Figure_12"]:
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(Path(__file__).with_name(name + ".py"))],
                       check=True, env=env)
