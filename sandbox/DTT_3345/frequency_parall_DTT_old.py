import json
import subprocess
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np

# --- CONFIGURATION ---
INPUT_FILE = "init_points.json"
OUTPUT_FILE = "frequencies.json"
NUM_WORKERS = 20  # Set to the number of CPU cores you want to use
CLI_COMMAND = "pyiof_fcalc"

def process_chunk(chunk_id, chunk_data):
    """Saves a chunk to disk, runs pyiof_fcalc on it, and returns the result."""
    chunk_in = f"_temp_init_{chunk_id}.json"
    chunk_out = f"_temp_freq_{chunk_id}.json"

    # Save chunk
    with open(chunk_in, "w") as f:
        json.dump(chunk_data, f)

    # Run the CLI tool for this chunk
    cmd = [CLI_COMMAND, "--input", chunk_in, "--output", chunk_out]
    subprocess.run(cmd, check=True)

    # Read output chunk back
    with open(chunk_out, "r") as f:
        freq_res = json.load(f)

    # Cleanup temporary files
    os.remove(chunk_in)
    os.remove(chunk_out)

    return freq_res

def main():
    with open(INPUT_FILE, "r") as f:
        data = json.load(f)

    # Determine if "init_points" sub-dictionary exists or if points are top-level
    is_wrapped = "init_points" in data
    points = data["init_points"] if is_wrapped else data

    # Find total length from one of the vector arrays
    sample_key = next(k for k, v in points.items() if isinstance(v, list))
    total_pts = len(points[sample_key])
    
    print(f"Total points to process: {total_pts} across {NUM_WORKERS} workers")

    # Split indices into N chunks
    indices = np.array_split(np.arange(total_pts), NUM_WORKERS)
    chunks = []
    
    for idx_array in indices:
        # Create a deep copy of root metadata (preserves 'equilibrium_file', species info, etc.)
        chunk_root = {k: v for k, v in data.items() if k != "init_points"}
        
        # Slice array keys for this worker
        chunk_pts = {}
        for key, val in points.items():
            if isinstance(val, list):
                chunk_pts[key] = [val[i] for i in idx_array]
            else:
                chunk_pts[key] = val

        # Re-assign sliced points back into chunk
        if is_wrapped:
            chunk_root["init_points"] = chunk_pts
        else:
            chunk_root.update(chunk_pts)
            
        chunks.append(chunk_root)

    # Execute in parallel
    results = []
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as executor:
        futures = [
            executor.submit(process_chunk, i, chunks[i]) 
            for i in range(len(chunks))
        ]
        for future in futures:
            results.append(future.result())

    # Merge frequency arrays back together
    merged_freq = {}
    freq_keys = results[0].keys()
    for key in freq_keys:
        if isinstance(results[0][key], list):
            merged_freq[key] = []
            for res in results:
                merged_freq[key].extend(res[key])
        else:
            # Preserve non-list metadata from the first result
            merged_freq[key] = results[0][key]

    # Save final output
    with open(OUTPUT_FILE, "w") as f:
        json.dump(merged_freq, f, indent=4)

    print(f"Successfully calculated and merged frequencies to {OUTPUT_FILE}")
if __name__ == "__main__":
    main()