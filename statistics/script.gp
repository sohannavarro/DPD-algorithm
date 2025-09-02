# Set output format
set terminal pngcairo enhanced font "Arial,12"
set output "plot.png"

# Labels and title
set xlabel "Time step (dt)"
set ylabel "Y (7th column)"
set title "Data from 2nd line of files"

# Key/legend position
set key top left

# Function to extract "dt" value from filenames like "statistics_l0.500_dt0.001.dat"
extract_dt(s) = real(substr(s, strstrt(s, "_dt")+3, strstrt(s, ".dat")-1))
extract_l(s) = real(substr(s, strstrt(s, "_l")+2, strstrt(s, "_dt")-1))
print extract_dt("statistics_l0.5000_dt0.0010.dat")

# List of files (replace with your actual filenames)
files = "statistics_l0.5000_dt0.0010.dat statistics_l0.5000_dt0.0100.dat statistics_l0.5000_dt0.1000.dat statistics_l0.6000_dt0.1000.dat statistics_l0.6000_dt0.0100.dat statistics_l0.6000_dt0.0010.dat statistics_l0.6500_dt0.1000.dat statistics_l0.6500_dt0.0100.dat statistics_l0.6500_dt0.0010.dat"

# Plot with error bars
plot for [file in files] \
     "<sed -n '2p' ".file u (extract_dt(file)):7:8 w yerrorbars pt 7 ps 1.5 lc rgb "red" title sprintf("dt=%.3f", extract_l(file))
