#!/bin/bash

# activate virtual environment
source venv/bin/activate

# run the python code, passing along anything typed after ./run.sh
python3 bode_plot.py "$@"
