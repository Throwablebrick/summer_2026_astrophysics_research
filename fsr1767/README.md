# Python scripts
## standalone
### main.py
takes in command line arguments to generate the plots in a screen and to images/,
all will generate every file, 
new will change whether llr uses the entire RRL_bul.csv or the new curated regen_ppt_figs.csv and change a few plots directly
one of which is plot 9, the histogram of concentric rings, which also checks for the argument ind which makes individual colors into their own plots
to run a plot give it's number as an argument, to find it's number look at it's if statement's numbs index and add 1
to add a new plot add another false to the numbs list and the appropriate case in the match block
this file doesn't use absolute paths so only call it from the directory it's located in.
### remove_colon.py
when we manually copy and pasted the sky sections the copy and paste sections had the hours minutes seconds separated by : and so I wrote this to separate them out
it also manually rounds the values to only two decimal places because that's what the telescope config files wanted but can be commented out if you don't need that(lines 13-15)
### 4rrab_ex.py
really just a fill in the blanks of someone else's code so that I could reference how to do it
jd_night1-n comes from something like FSR1767_RRL_RVcurves_OLD/FSR1767_RRL_RVcurves_OLD/21526.rv2
time of brightness comes from the RRabc.dat file as does pulsation period and ampV(eampV just stays the same, don't touch it)(table of what's what for RRabc is in BDBS_Data/README)
line of sight velocity and uncertainty line of sight velocity came from averaging the good measurements from the entries of the entries of fsr1767_xcsao.log that match the first line of the corresponding file like FSR1767_RRL_RVcurves_OLD/FSR1767_RRL_RVcurves_OLD/21526.rv2
then you make sure you check for what template and spline to use with an if statement and set your graph limits and it'll work
### config/add_to_file.py
used to generate candidates for the telescope config file
uncomment the lines with the print statements that you need and copy and paste them into the fsr1767.fld file
the fsr1767.fld file uses example.fld as a base and both example.fld and NGCwhatever.fld as general references
there's a series of 6 lines commented out that are used to generate the two special manual inputs to the file
there's also a series of 5 commented lines of an old attempt to get ra and dec values applied to RRabc.dat before I got RRabc_gaia.csv that I kept because the methods are interesting and took a good amount of time to write
in general it will pring out the lines of a given category if you uncomment the coresponding line and then you copy and paste the output into your fld file
### howSpreadOut.py
shows how spread out the sky fibers choices are by graphing them.
It needs you to take in the output file from the remove_colon.py so you need to run that first with commas instead of spaces and a proper header that you can add manually to match what it expects
## 'closest80' pipeline
if you just need to run this without knowing or remembering how just execute the closest80/everything.fish file and it will generate a bunch of rv lines in closest80/images/
#### everything.fish
/home/smu/marceline/graph/fsr1767/average_RRL.py regen
rm -r /home/smu/marceline/graph/fsr1767/closest80/ogle_files
rm -r /home/smu/marceline/graph/fsr1767/closest80/images
mkdir /home/smu/marceline/graph/fsr1767/closest80/images
/home/smu/marceline/graph/fsr1767/closest80/make_plots.py regen
### average_RRL.py
the goal of this file is to make a new file with added average rv and error for said average
it starts with good_spectra_fsr1767.csv which was selected one way or another by Dr. Kunder and sent to me.
it also patches the error values for M0_2017 and per_2017 with the values of M0 or per
after all this updating it writes this out to closest80/closest_RR_FSR1767_with_avg.csv to be used in make_plots.py
### make_plots.py
the goal here is to turn all observations of each star in closest80/closest_RR_FSR1767_with_avg.csv and make rv line graphs in closest80/images/
first it splits up all the observations of each star in closest80/closest_RR_FSR1767_with_avg.csv into it's own file withing closest80/ogle_files/ if the regen flag is passed
then there's a bunch of the default code shared with 4rrab_ex.py before it hits a loop through each file in closest80/ogle_files/
sets all the singular values to the first listed one(they're all the same value for these fields)
adds the requisite values to the columns for the array based variables and converts them to a numpy array because that's what the template code requires
checks which template and spline to use based on pulsation period
saves the systemic velocity and it's error back to closest80/closest_RR_FSR1767_with_avg.csv but side note I am not sure if I was instead asked to record the line of sight velocity or if this is ever used either way
then it makes and saves the plot, nothing very special
### 6graph.py
this actually isn't called by everything.fish and also requires you to move 6 of the csv files in closest80/ogle_files/ to a new directory you create closest80/ogle_files/sub/
the only difference here is that it calls subplots and adds these two error lines which are a set distance above and below the line
to properly put each plot in it's figure there's some light modulo and floor division done which is always fun
# data files
I'm just going to list these in the order they're listed
## 80closest_RR_FSR1767.csv and ..\_2017.csv
these are somewhat self explanatory, they're the closest 80 lyrae stars
the \_2017.csv file also has updated M0 and per values to match the same time period of the other measurements
generally I only use the 2017 one at this point
## batched_real.csv
this is the match between regen_ppt_figs.csv and FSR1767_gaia_.1.csv
It used to be called matched_real.csv but I wanted to be able to quickly tab autocomplete main.py without having to go to the third letter so I changed the first letter to a b
## BDBS_RRL_matched.csv
I believe this is a match between FSR1767_gaia_ext.csv and RRL_bul.dat
this isn't used anymore and batched_real or new_matched is used instead
## closest_6_lyrae.csv
it is what it says it is
This might not be used anymore but it was generated by main.py in a now commented line
## FSR1767 \_gaia_.1.csv \_gaia_ext.csv \_goodrv.csv
\_ext is the extended gaia data that has maybe a little too many stars but when you need to make sure that you'll get everything use this one
\_gaia_.1 is those within 0.1 degrees of the cluster(or maybe the field) most of the plots use this one
\_goodrv is the ones that are within the rv of the cluster
## fsr1767_xcsao.log
the log file from some telescope reading or something, it was used to get some of the data for 4rrab_ex.py
## good_specta_fsr1767.csv
this is from when I manually reviewed the spectra and removed all but the good ones, this is used in average_RRL.py because it makes the spectra lines
## new_matched.csv
should be a match between 80closest_RR_FSR1767.csv and gaia.
this is used in main if you pass it the new flag
## old_..
these files are backups because I deleted one or two entries from their originals
I haven't needed them so disregard unless that seems useful to you
## regen_ppr_figs.csv
a match between 80closest_RR_FSR1767 and something else or might just be from a specific curation of it
used by main.py if you pass the new flag
## RRL_bul.csv .dat
raw RRL data that I was given, in either csv or dat
used in main.py
## sky_positions.csv
hand picked sky positions
## special6.csv
the gaia data of the closest 6 lyrae stars, there's only 3 of them
used in main.py for a cmd shouldn't need to mess with
