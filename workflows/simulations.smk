# Specify the configuration file
# configfile: "config_artificial.yaml"

import yaml
import numpy as np
import pandas as pd
import os
import sys

# sys.path.insert(0, '../../Dev/')
sys.path.insert(0, '../')
from WWdec.main import *

# Add the path to the simulation_utils.py file
sys.path.insert(0, os.path.dirname(__file__))

# Import functions from utils.py
from simulation_utils import (
    generate_final_df,
)

# Define paths dynamically from the configuration file
VOC_DIR = config["simulation"]["directory"]
OUTPUT_DIR = config["simulation"]["output_dir"]
VARIANT_NAMES = config["simulation"]["variant_names"]
MVALUE_LIST = config["simulation"]["mvalue_list"]
BW_LIST = config["simulation"]["bw_list"]

# Rule to define the final outputs of the workflow
rule all:
    input:
        expand(
            "{output_dir}/final_results.csv",
            output_dir=[OUTPUT_DIR]
        )

# Rule to simulate data
rule simulate_data:
    output:
        csv=f"{OUTPUT_DIR}/simulated_mval{{mvalue}}_bw{{bw}}.csv",
        ground_truth=temp(f"{OUTPUT_DIR}/ground_mval{{mvalue}}_bw{{bw}}.csv"),
        cov_matrix=f"{OUTPUT_DIR}/covmat_mval{{mvalue}}_bw{{bw}}.csv"
    params:
        a1=config["simulation"]["a1"],
        m1=config["simulation"]["m1"],
        rng_seed=config["simulation"]["rng_seed"],
        points=config["simulation"]["points"],
        mu=config["simulation"]["mu"],
        n=config["simulation"]["n"],
        dropout_prob=lambda wildcards: float(wildcards.mvalue),  # Use mvalue as dropout_prob
        mut_rate=config["simulation"]["mut_rate"],
        overdisp=config["simulation"]["overdisp"]
    run:
        # Simulate data
        final_df, xx1, bb1, yy1, observed_counts, coverage_matrix = generate_final_df(
            rng_seed=params.rng_seed,
            directory=VOC_DIR,
            variant_names=VARIANT_NAMES,
            points=params.points,
            a1=np.array(params.a1),
            m1=np.array(params.m1),
            mu=params.mu,
            n=params.n,
            dropout_prob=params.dropout_prob,  # Dynamically set dropout_prob
            mut_rate=params.mut_rate,
            overdisp=params.overdisp
        )

        # compute the observed missing value rate 
        final_df["mval2"] = (coverage_matrix < 1).mean()

        # Save simulated data
        final_df.to_csv(output.csv, index=False)

        # Save coverage matrix
        pd.DataFrame(coverage_matrix).to_csv(output.cov_matrix, index=False)

        # Generate and save ground truth
        ground_df = pd.DataFrame(
            bb1.T,
            index=pd.to_datetime(xx1, unit="D", origin="1970-01-01"),
            columns=VARIANT_NAMES
        )
        ground_df_melted = ground_df.reset_index().melt(
            id_vars="index", value_name="ground", var_name="variant"
        )
        
        # compute the observed missing value rate 
        ground_df_melted["mval2"] = (coverage_matrix < 1).mean()
        ground_df_melted.to_csv(output.ground_truth, index=False)

# Rule to perform robust deconvolution
rule deconvolve_robust:
    input:
        csv=f"{OUTPUT_DIR}/simulated_mval{{mvalue}}_bw{{bw}}.csv"
    output:
        csv=temp(f"{OUTPUT_DIR}/robust_mval{{mvalue}}_bw{{bw}}.csv")
    params:
        bw=lambda wildcards: float(wildcards.bw),
        variant_names=VARIANT_NAMES
    run:
        # Load simulated data
        final_df = pd.read_csv(input.csv)

        # Ensure correct data types
        final_df["pos"] = pd.to_numeric(final_df["pos"], errors="coerce")
        final_df["value"] = pd.to_numeric(final_df["value"], errors="coerce")
        final_df["date"] = pd.to_datetime(final_df["date"], errors="coerce")

        # Perform robust deconvolution
        t_kdec = KernelDeconv(
            final_df[params.variant_names],
            final_df["value"],
            final_df["date"],
            kernel=GaussianKernel(params.bw),
            confint=WaldConfint(
                scale="logit",
                pseudofrac=0.01,
                quasi=True,
                method="strat"
            )
        )
        t_kdec = t_kdec.deconv_all()
        # Save results
        res = t_kdec.fitted.sort_index().reset_index()
        res.to_csv(output.csv, index=False)

# Rule to perform OLS deconvolution
rule deconvolve_ols:
    input:
        csv=f"{OUTPUT_DIR}/simulated_mval{{mvalue}}_bw{{bw}}.csv"
    output:
        csv=temp(f"{OUTPUT_DIR}/ols_mval{{mvalue}}_bw{{bw}}.csv")
    params:
        bw=lambda wildcards: float(wildcards.bw),
        variant_names=VARIANT_NAMES
    run:
        # Load simulated data
        final_df = pd.read_csv(input.csv)

        # Ensure correct data types
        final_df["pos"] = pd.to_numeric(final_df["pos"], errors="coerce")
        final_df["value"] = pd.to_numeric(final_df["value"], errors="coerce")
        final_df["date"] = pd.to_datetime(final_df["date"], errors="coerce")

        # Perform OLS deconvolution
        t_kdec2 = KernelDeconv(
            final_df[params.variant_names],
            final_df["value"],
            final_df["date"],
            kernel=GaussianKernel(params.bw),
            reg=NnlsReg(),
            confint=WaldConfint(
                scale="logit",
                pseudofrac=0.01,
                quasi=True,
                method="strat"
            )
        )
        t_kdec2 = t_kdec2.deconv_all()
        # Save results
        res2 = t_kdec2.fitted.sort_index().reset_index()
        res2.to_csv(output.csv, index=False)

# Rule to merge results
rule merge_results:
    input:
        robust=f"{OUTPUT_DIR}/robust_mval{{mvalue}}_bw{{bw}}.csv",
        ols=f"{OUTPUT_DIR}/ols_mval{{mvalue}}_bw{{bw}}.csv",
        ground_truth=f"{OUTPUT_DIR}/ground_mval{{mvalue}}_bw{{bw}}.csv"
    output:
        csv=temp(f"{OUTPUT_DIR}/merged_mval{{mvalue}}_bw{{bw}}.csv")
    params:
        mvalue=lambda wildcards: float(wildcards.mvalue),
        bw=lambda wildcards: float(wildcards.bw)
    run:
        import pandas as pd

        # Load results
        robust_df = pd.read_csv(input.robust)
        ols_df = pd.read_csv(input.ols)
        ground_df = pd.read_csv(input.ground_truth)

        # Melt the robust results
        robust_melted = robust_df.melt(
            id_vars=["index"], 
            var_name="variant", 
            value_name="estimate"
        )

        # Melt the OLS results
        ols_melted = ols_df.melt(
            id_vars=["index"], 
            var_name="variant", 
            value_name="estimate2"
        )

        # Merge the melted results
        merged = pd.merge(robust_melted, ols_melted, on=["index", "variant"], suffixes=("_robust", "_ols"))

        # Merge with ground truth
        merged = pd.merge(merged, ground_df, on=["index", "variant"])

        # Add metadata
        merged["mval"] = params.mvalue
        merged["bw"] = params.bw

        # Save merged results
        merged.to_csv(output.csv, index=False)

# Rule to concatenate results
rule concatenate_results:
    input:
        expand(
            f"{OUTPUT_DIR}/merged_mval{{mvalue:.2f}}_bw{{bw:.2f}}.csv",
            mvalue=MVALUE_LIST,
            bw=BW_LIST
        )
    output:
        csv=f"{OUTPUT_DIR}/final_results.csv"
    run:
        import pandas as pd

        # Concatenate all merged files
        dfs = [pd.read_csv(file) for file in input]
        final_df = pd.concat(dfs, ignore_index=True)

        # Save the concatenated DataFrame
        final_df.to_csv(output.csv, index=False)





