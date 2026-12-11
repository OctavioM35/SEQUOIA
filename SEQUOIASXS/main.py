#main.py

import os
import sys

# Limit thread pools and use Numba's fork-safe workqueue layer before any
# scientific/ML libraries are imported, preventing OpenMP fork aborts when npool > 1.
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_THREADING_LAYER", "workqueue")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import sxs

from config import *
from pathlib import Path
from sequoiasxs.pipeline.process_event import process_event
from sequoiasxs.supported_surrogates.install_surrogates import install_surrogates


ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def main():
    """
    Main program for SEQUOIASXS
    """
    events_with_issues = []

    if install_surrogates == True:
           install_surrogates()
  
    total_events = len(sxs_simulation)
    print(f"Found {total_events} event(s)")
    for surrogate_model in surrogate_model_to_use:
        print("\n" + "=" * 60)
        print(f"Using surrogate model: {surrogate_model}")
        print("=" * 60)

        for i, sim in enumerate(sxs_simulation, start=1):
            print("\n" + "=" * 60)
            print(f"Processing event {sim}")
            print(f"Event {i}/{total_events}")
            print("=" * 60)
                    
            problem = process_event(sim,surrogate_model,results)

            if problem is not None:
                    events_with_issues.append(
                        (sim, surrogate_model, problem)
                    )

    print("\n" + "=" * 60)
    print("Pipeline execution completed")
    print("=" * 60)

    print("Events with issues: ")

    for folder, surrogate_model, reason in events_with_issues:
                print(f"  - {folder} ({surrogate_model}): {reason}")
    print('Number of events with issues: ' , len(events_with_issues))


if __name__ == "__main__":
    main()