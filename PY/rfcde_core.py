import os
import argparse
import json
import time
import multiprocessing
from typing import Any, Optional, Tuple

import numpy as np
import rfcde

N_JOBS = 12
DEBUG_SIZE = None
_prediction_state: Optional[Tuple[Any, np.ndarray, np.ndarray, Any, str]] = None


def load_dict_from_json(json_path):
    f = open(json_path, mode="r")
    ret = json.load(f)
    f.close()
    return ret


def _predict_chunk(chunk):
    chunk_index, start, end = chunk
    if _prediction_state is None:
        raise RuntimeError("Prediction workers were not initialized")
    forest, features_in_full, z_grid, bandwidth, data_dir = _prediction_state
    partial_path = os.path.join(
        data_dir, "cde_pred_part_%04d.npy" % chunk_index
    )
    density = forest.predict(features_in_full[start:end], z_grid, bandwidth)
    np.save(partial_path, density)
    return partial_path


def rfcde_core(data_dir):
    global _prediction_state
    features_in_train = np.load(os.path.join(data_dir, "features_in_train.npy")) # (n_samples_train, n_features_in)
    features_out_train = np.load(os.path.join(data_dir, "features_out_train.npy")) # (n_samples_train, n_responses)
    features_in_full = np.load(os.path.join(data_dir, "features_in_full.npy")) # (n_samples_full, n_features_in)
    cde_grid_matrix = np.load(os.path.join(data_dir, "cde_grid_matrix.npy")) # (n_bins, n_responses)
    train_row_indices = np.load(
        os.path.join(data_dir, "features_in_train_row_indices.npy")
    )
    full_row_indices = np.load(
        os.path.join(data_dir, "features_in_full_row_indices.npy")
    )
    if (len(train_row_indices) != len(features_in_train) or
            len(features_out_train) != len(features_in_train) or
            len(full_row_indices) != len(features_in_full)):
        raise ValueError("Row-index sidecars must align with their feature matrices")
    if DEBUG_SIZE is not None:
        features_in_train = features_in_train[:DEBUG_SIZE, :]
        features_out_train = features_out_train[:DEBUG_SIZE, :]
        features_in_full = features_in_full[:DEBUG_SIZE, :]
        train_row_indices = train_row_indices[:DEBUG_SIZE]
        full_row_indices = full_row_indices[:DEBUG_SIZE]
    param_dict = load_dict_from_json(os.path.join(data_dir, "model_parameters.json"))
    bandwidth = param_dict["bandwidth"]
    if bandwidth == "auto":
        bandwidth = "normal_reference"
    print("In Python: fitting RFCDE")
    ts = time.time()
    forest = rfcde.RFCDE(
        n_trees=param_dict["n_trees"],
        mtry=param_dict["mtry"],
        node_size=param_dict["node_size"],
        n_basis=param_dict["n_basis"]
    )
    forest.train(features_in_train, features_out_train)
    print("In Python: fitted RFCDE in %.2f seconds; now predicting" % (
        time.time() - ts)
    )
    ts_pred = time.time()
    eval_points_list = [cde_grid_matrix[:, i_z] for i_z in range(cde_grid_matrix.shape[1])]
    grid_list = np.meshgrid(*eval_points_list, indexing="ij")
    z_grid = np.stack(grid_list, axis=-1).reshape(
        -1, len(eval_points_list), order="F"
    )
    np.save(os.path.join(data_dir, "cde_prediction_grid.npy"), z_grid)
    
    if N_JOBS > 1:
        chunk_size = max(1, (len(features_in_full) + N_JOBS - 1) // N_JOBS)
        chunks = [
            (i, start, min(start + chunk_size, len(features_in_full)))
            for i, start in enumerate(range(0, len(features_in_full), chunk_size))
        ]
        _prediction_state = (forest, features_in_full, z_grid, bandwidth, data_dir)
        with multiprocessing.get_context("fork").Pool(
            min(N_JOBS, len(chunks))
        ) as pool:
            partial_paths = pool.map(_predict_chunk, chunks)
        density = np.concatenate(
            [np.load(partial_path) for partial_path in partial_paths], axis=0
        )
    else:
        density = forest.predict(features_in_full, z_grid, bandwidth)
    # density is (n_samples_full, n_total_grid_points)
    print("In Python: RFCDE inference done in %.2f seconds on %d jobs" % (
        time.time() - ts_pred, N_JOBS)
    )
    np.save(
        os.path.join(data_dir, "cde_pred.npy"), density
    )
    np.save(
        os.path.join(data_dir, "train_row_indices_used.npy"),
        train_row_indices
    )
    np.save(
        os.path.join(data_dir, "prediction_row_indices.npy"),
        full_row_indices
    )



if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data_dir", type=str, help="Directory of input/output data")
    args = parser.parse_args()
    data_dir = args.data_dir
    assert os.path.exists(data_dir)
    rfcde_core(data_dir)
