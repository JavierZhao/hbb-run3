#!/bin/bash
cd /uscms/home/zzhao2/nobackup/hbb-run3/condor_sf
run() { n=$(echo "$1" | tr ' ' '_'); apptainer exec -B /uscms -B /uscms_data -B /cvmfs -B /tmp --env X509_USER_PROXY=/uscms/home/zzhao2/x509up_u25132 --env PYTHONUNBUFFERED=1 /cvmfs/unpacked.cern.ch/registry.hub.docker.com/coffeateam/coffea-dask-almalinux8:2025.10.2-py3.10 python3 jec_check.py --only "$1" --files 3 --events 100000 --out figures_jec/jec_ratio_$n.csv > figures_jec/log_$n.txt 2>&1; }
run "2023BPix QCDmu v12" & run "2024 QCDmu v15" & wait
run "2022EE ttbar v14"
echo ALLDONE
