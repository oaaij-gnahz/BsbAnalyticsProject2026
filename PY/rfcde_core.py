import os
import argparse
import json
import time

import numpy as np
import rfcde

def load_dict_from_json(json_path):
    f = open(json_path, mode="r")
    ret = json.load(f)
    f.close()
    return ret

def rfcde_core(data_dir):
    features_in_train = np.load(os.path.join(data_dir, "features_in_train.npy")) # (n_samples_train, n_features_in)
    features_out_train = np.load(os.path.join(data_dir, "features_out_train.npy")) # (n_samples_train, n_responses)
    features_in_full = np.load(os.path.join(data_dir, "features_in_full.npy")) # (n_samples_full, n_features_in)
    cde_grid_matrix = np.load(os.path.join(data_dir, "cde_grid_matrix.npy")) # (n_bins, n_responses)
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
    grid_list = np.meshgrid(eval_points_list)
    z_grid = np.array(grid_list).T
    # density is (n_samples_full, n_total_grid_points)
    density = forest.predict(features_in_full, z_grid, bandwidth)
    print("In Python: RFCDE inference done in %.2f seconds" % (
        time.time() - ts_pred)
    )
    np.save(
        os.path.join(data_dir, "cde_pred.npy"), density
    )



if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data_dir", type=str, help="Directory of input/output data")
    args = parser.parse_args()
    data_dir = args.data_dir
    assert os.path.exists(data_dir)
    rfcde_core(data_dir)
