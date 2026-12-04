#!/bin/bash
# Start the Genome Assembly web module on port 6971.
#
# The app is launched with the interpreter from its own conda environment, so
# nothing needs to be activated first and the module stays independent of the
# main lab suite running on 6970.

ENV_BIN=/path/to/home/miniconda3/envs/genomeasm/bin
HERE="$(dirname "$(readlink -f "$0")")"

if [ ! -x "${ENV_BIN}/python" ]; then
    echo "The genomeasm environment is missing. Build it with:"
    echo "  ./env/setup_env.sh"
    exit 1
fi

cd "${HERE}" || exit 1
exec "${ENV_BIN}/python" app_assembly.py
