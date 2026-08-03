#!/usr/bin/env python3
"""
Run comparison between Python solver and MATLAB results for trussed frame examples.
"""
import os
import sys
import numpy as np

# Add parent directory to path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from scripts.main import run_analysis, compare_with_matlab


def run_trussed_frame_comparison():
    """Run both elastic and plastic trussed frame analyses and compare with MATLAB."""

    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    job_folder = os.path.join(base_dir, "job_folder")

    results = {}

    # Test cases
    test_cases = [
        {
            "name": "Elastic Trussed Frame",
            "input": os.path.join(
                job_folder, "trussed_frame_elastic", "trussed_frame_elastic.dat"
            ),
            "matlab_output": os.path.join(
                job_folder,
                "trussed_frame_elastic",
                "trussed_frame_elastic-OUTPUT_FLAGOUT.txt",
            ),
        },
        {
            "name": "Plastic Trussed Frame",
            "input": os.path.join(
                job_folder, "trussed_frame_plastic", "trussed_frame_plastic.dat"
            ),
            "matlab_output": os.path.join(
                job_folder,
                "trussed_frame_plastic",
                "trussed_frame_plastic-OUTPUT_FLAGOUT.txt",
            ),
        },
    ]

    for case in test_cases:
        print("\n" + "=" * 80)
        print(f"TEST CASE: {case['name']}")
        print("=" * 80)

        if not os.path.exists(case["input"]):
            print(f"Input file not found: {case['input']}")
            continue

        try:
            # Run Python analysis
            solver, problem = run_analysis(case["input"], verbose=True)

            # Write Python output
            output_dir = os.path.dirname(case["input"])
            base_name = os.path.splitext(os.path.basename(case["input"]))[0]
            python_output = os.path.join(output_dir, f"{base_name}-PYTHON_OUTPUT.txt")
            solver.write_output_file(python_output)
            print(f"\nPython output written to: {python_output}")

            # Compare with MATLAB if available
            if os.path.exists(case["matlab_output"]):
                comparison = compare_with_matlab(
                    solver, case["matlab_output"], verbose=True
                )
                results[case["name"]] = comparison
            else:
                print(f"MATLAB output not found: {case['matlab_output']}")

        except Exception as e:
            print(f"Error running {case['name']}: {e}")
            import traceback

            traceback.print_exc()

    # Summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)

    for name, result in results.items():
        print(f"\n{name}:")
        print(f"  Increments compared: {result['n_compared']}")
        print(f"  Max displacement diff: {result['displacement_diff'].max():.6e}")
        print(f"  Max force diff: {result['force_diff'].max():.6e}")
        print(f"  Max load factor diff: {result['lambda_diff'].max():.6e}")


if __name__ == "__main__":
    run_trussed_frame_comparison()
