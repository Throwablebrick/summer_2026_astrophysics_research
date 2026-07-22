#!/usr/bin/fish
/home/smu/marceline/graph/fsr1767/average_RRL.py regen
rm -r /home/smu/marceline/graph/fsr1767/closest80/ogle_files
rm -r /home/smu/marceline/graph/fsr1767/closest80/images
mkdir /home/smu/marceline/graph/fsr1767/closest80/images
/home/smu/marceline/graph/fsr1767/closest80/make_plots.py regen
