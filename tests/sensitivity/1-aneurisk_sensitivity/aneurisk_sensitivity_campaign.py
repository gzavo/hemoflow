import easyvvuq as uq
from dask.distributed import Client
import argparse
import os
import shutil
import time
import numpy as np
import glob

# Repository root (this file lives in tests/<kind>/<case>/)
SOFTWARE_PATH = os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
)
# HEMOFLOW_PATH='/mnt/d/1_Github/VascuTreatCFD/hemoflowcfd/build/hemoflow'
HEMOFLOW_PATH = os.path.join(SOFTWARE_PATH, "build-gpu", "hemoFlow")
HEMOFLOW_PATH = os.path.abspath(HEMOFLOW_PATH)
PREPRPOCESSOR_PATH = os.path.join(SOFTWARE_PATH, "preprocessor", "main.py")
PREPRPOCESSOR_PATH = os.path.abspath(PREPRPOCESSOR_PATH)
SACK_SCRIPT_PATH = os.path.abspath(os.path.join(SOFTWARE_PATH, "utils", "sack_mean_velocity.py"))
# MPI launcher of the NVIDIA HPC SDK that built the GPU solver (override with $MPIRUN)
_NVC = shutil.which("nvc++")
MPIRUN = os.environ.get("MPIRUN") or (
    os.path.join(os.path.dirname(os.path.realpath(_NVC)), "..", "..", "comm_libs", "mpi", "bin", "mpirun")
    if _NVC else "mpirun"
)
MPIRUN = os.path.abspath(MPIRUN) if os.sep in MPIRUN else MPIRUN
# One MPI rank = one GPU. The case runs on the GPU of rank 0.
MPI_RANKS = 1
TEMPLATE_DIR_PATH = "campaign_dir"
TEMPLATE_DIR_PATH = os.path.abspath(TEMPLATE_DIR_PATH)


def run_sensitivity_study(client_param):
    """
    Usage of EasyVVUQ for simulation verification study
    """
    work_dir = os.path.dirname(os.path.abspath(__file__))
    campaign = uq.Campaign(name="temp_aneurisk_sensitivity_", work_dir=work_dir)

    params = {
        "u": {"type": "float", "default": 0.8},
        "l": {"type": "integer", "default": 100},
        "q": {"type": "integer", "default": 100},
        "dt": {"type": "float", "default": 5e-6},
        "dx": {"type": "float", "default": 0.1},
        "elem": {"type": "integer", "default": int(5e4)},
        "save_dt": {"type": "float", "default": 0.016},  # default 0.016
        "cycle": {"type": "integer", "default": 2},  # cardiac cycles; output of the last one
    }
    save_frames=np.array([10,20,40,50,60])

    vary = {
        #"dx": [0.2,0.15,0.1,0.08,0.06,0.05],
        #"dt": [3e-5,2e-5,1e-5,9e-6,8e-6],
        #"dt": [3e-5,2e-5,1e-5,9e-6,8e-6],
        "save_dt": 0.8/save_frames  # 0.8 s: period of the inlet waveform
    }

    encoder = uq.encoders.GenericEncoder(
        template_fname="{}/campaign_dir/input.template".format(work_dir),
        delimiter="$",
        target_filename="input.xml",
    )
    encoder_vox = uq.encoders.GenericEncoder(
        template_fname="{}/campaign_dir/vox_config.template".format(work_dir),
        delimiter="$",
        target_filename="input/input_aneurisk_vox.config",
    )

    decoder = uq.decoders.SimpleCSV(target_filename="postProc/static_data.csv", output_columns=['ane_0_velocity_vol_avg'])


    actions = uq.actions.Actions(
        uq.actions.CreateRunDirectory(root=work_dir, flatten=True),
        uq.actions.ExecuteLocal("cp --recursive " + TEMPLATE_DIR_PATH + "/. ./"),
        uq.actions.Encode(encoder_vox),
        # Voxelization
        uq.actions.ExecuteLocal(
            f"conda run --live-stream -n hemoflow python {PREPRPOCESSOR_PATH} ./input/input_aneurisk_vox.config"
        ),
        uq.actions.Encode(encoder),
        # Simulation
        #!RUNNING ON 6 CORES
        uq.actions.ExecuteLocal(f"{MPIRUN} -n {MPI_RANKS} " + HEMOFLOW_PATH + " input.xml"),
        # Volume-averaged velocity in the aneurysm sac, livestream for stdio
        uq.actions.ExecuteLocal(
            f"conda run --live-stream -n hemoflow python {SACK_SCRIPT_PATH} output "
            "input/C0002_aneurysm_sac.stl -o postProc/sack_velocity.csv -s postProc/static_data.csv"
        ),
        uq.actions.Decode(decoder),
    )

    campaign.add_app(name="hemoflow_sensitivity_", params=params, actions=actions)

    campaign.set_sampler(uq.sampling.Grid_Sampler(vary))

    campaign.execute(pool=client_param).collate()
    print("Simulation finished.")

    data_frame = campaign.get_collation_result()
    print(data_frame)
    data_frame.to_csv("sensitivity_output.csv")

    time.sleep(5)  # why 180 sec?


if __name__ == "__main__":

    """
    Parsing arguments to specify type of run. Possible options:
    --local - running locally (default).
    --slurm - running using SLURM with default option dask-jobqueue - deploy Dask
              on common job queuing systems on HPC. Dask-mpi option also available
              for deploying Dask from within an existing MPI environment.
    """
    parser = argparse.ArgumentParser(
        description="EasyVVUQ applied to a vertical tube deflection (using DASK).",
        epilog="",
        formatter_class=argparse.RawTextHelpFormatter,
    )

    parser.add_argument(
        "--local", "-l", help="Run locally (default).", action="store_true", default=False
    )
    parser.add_argument(
        "--slurm",
        "-s",
        help="Run using SLURM instead of locally. Possible options: dask-jobqueue, dask-mpi.",
        default=None,
    )

    args = parser.parse_args()

    """
    Creating client from dask.distributed according chosen run type.
    """
    if args.local or args.slurm is None:
        print("Running locally")
        client = Client(processes=True, n_workers=1, threads_per_worker=1)
        run_sensitivity_study(client)
    elif args.slurm == "dask-jobqueue":
        print("Running with SLURM using dask-jobqueue.")
        from dask_jobqueue import SLURMCluster

        cluster = SLURMCluster(
            shebang="#!/bin/bash -l",
            job_extra=[
                "--output /net/archive/groups/plggsano/EasyVVUQ/slurm_outputs/slurm-%j.out",
                "--error /net/archive/groups/plggsano/EasyVVUQ/slurm_outputs/slurm-%j.err",
            ],
            queue="plgrid-short",
            project="plgsano2",
            cores=24,
            processes=8,
            memory="20GB",
            walltime="00:10:00",
            interface="ib0",
            scheduler_options={"interface": "eth55"},
        )
        cluster.job_cls.submit_command = "sbatch"
        cluster.submit_command = "sbatch"
        cluster.scale(jobs=8)
        client = Client(cluster)
        print(cluster)
        print(client)
        run_sensitivity_study(client)
    elif args.slurm == "dask-mpi":
        print("Running with SLURM using dask-mpi.")
        from dask_mpi import initialize
        from distributed.scheduler import logger
        import socket

        initialize()
        client = Client()

        host = client.run_on_scheduler(socket.gethostname)
        port = client.scheduler_info()["services"]["dashboard"]
        login_node_address = "login@pro.cyfronet.pl"  # Change this to the address/domain of your login node

        logger.info(f"ssh -N -L {port}:{host}:{port} {login_node_address}")

        from dask.distributed import performance_report

        with performance_report(filename="dask-report.html"):
            run_sensitivity_study(client)

        client.profile(filename="dask-profile.html")

    else:
        print("Incorrect slurm option specified!")
        exit(1)
