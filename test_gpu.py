import subprocess

import modal

app = modal.App("test-gpu")


@app.function(gpu="T4", timeout=120)
def check_gpu() -> str:
    return subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout


@app.local_entrypoint()
def main():
    print(check_gpu.remote())
