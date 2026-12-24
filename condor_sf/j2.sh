#!/bin/bash
# run a python script of this directory in the coffea container
exec apptainer exec -B /uscms_data,/uscms,/tmp,/cvmfs/cms-griddata.cern.ch /cvmfs/unpacked.cern.ch/registry.hub.docker.com/coffeateam/coffea-dask-almalinux8:2025.10.2-py3.10 python3 "$@"
