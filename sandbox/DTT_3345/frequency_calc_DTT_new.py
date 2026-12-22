import json
import subprocess
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np

# --- CONFIGURATION ---
INPUT_FILE = "3345_keV_init_points.json"
OUTPUT_FILE = "3345_keV_frequencies.json"
NUM_WORKERS = 20  # Set to the number of CPU cores you want to use
CLI_COMMAND = "pyiof_fcalc"

def process_single_point(worker_id, pt_idx, point_data):
    """Processes a single point. Returns the result dict on success, or None on failure."""
    pt_in = f"_temp_init_{worker_id}_{pt_idx}.json"
    pt_out = f"_temp_freq_{worker_id}_{pt_idx}.json"
    
    with open(pt_in, "w") as f:
        json.dump(point_data, f)
        
    cmd = [CLI_COMMAND, "--input", pt_in, "--output", pt_out]
    try:
        # capture_output prevents terminal spam from failing particles
        subprocess.run(cmd, check=True, capture_output=True)
        with open(pt_out, "r") as f:
            res = json.load(f)
    except subprocess.CalledProcessError:
        res = None  # The orbit failed to close
    finally:
        # Cleanup
        if os.path.exists(pt_in): os.remove(pt_in)
        if os.path.exists(pt_out): os.remove(pt_out)
        
    return res

def process_chunk_safe(chunk_id, chunk_data):
    """Fallback method: Process chunk point-by-point to isolate crashes."""
    is_wrapped = "init_points" in chunk_data
    points = chunk_data["init_points"] if is_wrapped else chunk_data
    
    sample_key = next(k for k, v in points.items() if isinstance(v, list))
    num_pts = len(points[sample_key])
    
    merged_res = None
    
    for i in range(num_pts):
        # Isolate single point data
        single_root = {k: v for k, v in chunk_data.items() if k != "init_points"}
        single_pts = {}
        for key, val in points.items():
            if isinstance(val, list):
                single_pts[key] = [val[i]]
            else:
                single_pts[key] = val
                
        if is_wrapped:
            single_root["init_points"] = single_pts
        else:
            single_root.update(single_pts)
            
        # Process this single point
        res = process_single_point(chunk_id, i, single_root)
        
        if res is not None:
            if merged_res is None:
                # Initialize dictionaries with lists on the first success
                merged_res = {k: ([] if isinstance(v, list) else v) for k, v in res.items()}
                # Pad earlier failed points with None
                for k in merged_res:
                    if isinstance(merged_res[k], list):
                        merged_res[k] = [None] * i
            
            # Append success
            for k, v in res.items():
                if isinstance(v, list):
                    merged_res[k].extend(v)
        else:
            # Append failure as None (JSON null) if we already found successful keys
            if merged_res is not None:
                for k, v in merged_res.items():
                    if isinstance(v, list):
                        merged_res[k].append(None)

    return merged_res if merged_res is not None else {}

def process_chunk(chunk_id, chunk_data):
    """Attempts to run the chunk in bulk. Falls back to single-point if it crashes."""
    chunk_in = f"_temp_init_{chunk_id}.json"
    chunk_out = f"_temp_freq_{chunk_id}.json"

    with open(chunk_in, "w") as f:
        json.dump(chunk_data, f)

    cmd = [CLI_COMMAND, "--input", chunk_in, "--output", chunk_out]
    try:
        # Run bulk. capture_output=True suppresses stdout/stderr to keep terminal clean on crash
        subprocess.run(cmd, check=True, capture_output=True)
        with open(chunk_out, "r") as f:
            freq_res = json.load(f)
            
        os.remove(chunk_in)
        os.remove(chunk_out)
        return freq_res
        
    except subprocess.CalledProcessError:
        print(f"Worker {chunk_id} hit a crashing particle! Falling back to point-by-point isolation...")
        if os.path.exists(chunk_in): os.remove(chunk_in)
        if os.path.exists(chunk_out): os.remove(chunk_out)
        
        # Fall back to isolating the bad particle(s)
        return process_chunk_safe(chunk_id, chunk_data)

def main():
    with open(INPUT_FILE, "r") as f:
        data = json.load(f)

    is_wrapped = "init_points" in data
    points = data["init_points"] if is_wrapped else data

    sample_key = next(k for k, v in points.items() if isinstance(v, list))
    total_pts = len(points[sample_key])
    
    print(f"Total points to process: {total_pts} across {NUM_WORKERS} workers")

    indices = np.array_split(np.arange(total_pts), NUM_WORKERS)
    chunks = []
    
    for idx_array in indices:
        if len(idx_array) == 0: continue
        
        chunk_root = {k: v for k, v in data.items() if k != "init_points"}
        chunk_pts = {}
        for key, val in points.items():
            if isinstance(val, list):
                chunk_pts[key] = [val[i] for i in idx_array]
            else:
                chunk_pts[key] = val

        if is_wrapped:
            chunk_root["init_points"] = chunk_pts
        else:
            chunk_root.update(chunk_pts)
            
        chunks.append(chunk_root)

    results = []
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as executor:
        futures = [
            executor.submit(process_chunk, i, chunks[i]) 
            for i in range(len(chunks))
        ]
        for future in futures:
            results.append(future.result())

    # Filter out completely failed chunks (empty dicts)
    valid_results = [r for r in results if r]
    if not valid_results:
        print("Error: ALL chunks failed entirely.")
        return

    # Merge frequency arrays back together
    merged_freq = {}
    freq_keys = valid_results[0].keys()
    
    for key in freq_keys:
        if isinstance(valid_results[0][key], list):
            merged_freq[key] = []
            for res in valid_results:
                # Ensure the key exists in this chunk before extending
                if key in res: 
                    merged_freq[key].extend(res[key])
        else:
            merged_freq[key] = valid_results[0][key]

    with open(OUTPUT_FILE, "w") as f:
        json.dump(merged_freq, f, indent=4)

    print(f"Successfully calculated and merged frequencies to {OUTPUT_FILE}")
    print("Particles that crashed were recorded as 'null' (None).")

if __name__ == "__main__":
    main()