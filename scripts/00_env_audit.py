"""Environment audit: hardware, python stack, scratch space."""
import json
import os
import shutil
import subprocess
import sys

CACHE = "/tmp/z10_cache"


def sh(cmd):
    try:
        return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()
    except Exception as exc:  # pragma: no cover
        return f"ERR {exc}"


def main():
    info = {
        "cpu": int(sh("nproc") or 0),
        "mem_gb": None,
        "gpu": sh("nvidia-smi -L 2>/dev/null") or "none",
        "python": sys.version.split()[0],
        "disk": sh("df -h / | tail -1"),
        "packages": {},
    }
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemTotal"):
                info["mem_gb"] = round(int(line.split()[1]) / 1e6, 1)
                break
    for mod in ["numpy", "scipy", "astropy", "astroquery", "sncosmo", "photutils",
                "reproject", "boto3", "s3fs", "skimage", "pandas", "matplotlib"]:
        try:
            m = __import__(mod)
            info["packages"][mod] = getattr(m, "__version__", "?")
        except Exception as exc:
            info["packages"][mod] = f"MISSING ({exc.__class__.__name__})"

    os.makedirs(CACHE, exist_ok=True)
    free = shutil.disk_usage(CACHE).free / 1e9
    info["cache_path"] = CACHE
    info["cache_free_gb"] = round(free, 1)
    info["scratch_cap_gb"] = 35

    print(json.dumps(info, indent=2))
    with open("logs/env_audit.json", "w") as fh:
        json.dump(info, fh, indent=2)


if __name__ == "__main__":
    main()
