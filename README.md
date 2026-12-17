# Mouse open-field locomotion analysis (DeepLabCut output)

Computes distance, speed (10 s bins) and time in the central zone from the Body_center
track of a DeepLabCut CSV. Written for the NP5102 final report (video m3v1mp4, the
DeepLabCut open-field mouse demo video; 30 fps, 640 x 480 px).

## Run
    pip install -r requirements.txt
    python mouse_locomotion_analysis.py TRACKING.csv --fps 30 --p-cut 0.3 --bin-s 10 \
        --arena 14 48 613 456 --outdir results

`--arena` is the arena bounds in pixels measured from frame 0. If omitted, the bounding box
of the valid body-centre track is used. Other defaults: `--jump-px 40`, `--max-gap 10`.

## Outputs (in `--outdir`)
summary.json, speed_bins.csv, sensitivity.csv (cutoffs 0.1, 0.2, 0.3, 0.5), per_frame.csv,
fig2_speed.png, fig3_trajectory.png

## Method
1. Body_center points with likelihood < cutoff are set to NaN.
2. Steps larger than the jump threshold between valid frames are set to NaN.
3. Gaps up to 10 frames are linearly interpolated; longer gaps stay missing.
4. Distance = frame-to-frame displacement (px); speed = distance x fps.
5. Central zone = middle 50% of arena width and height.

## Input
The filtered CSV from `deeplabcut.filterpredictions` (three header rows: scorer, bodyparts, coords).
Video source: DeepLabCut demo data (open-field mouse). Software: DeepLabCut 3.0.3 (PyTorch) for
tracking; this script was run with the versions in requirements.txt.

## R version
`mouse_locomotion_analysis.R` does the same analysis in base R (no packages needed):

    Rscript mouse_locomotion_analysis.R TRACKING.csv --fps 30 --p-cut 0.3 --bin-s 10 \
        --arena 14 48 613 456 --outdir results_R

or open it in RStudio, set `csv_file` in the settings block and run it. Outputs match the
Python version (same file names, plus `summary.txt`).

Expected values for m3v1mp4 with `--arena 14 48 613 456` and cutoff 0.3 (use these to check your run):
total path length 8,132 px; mean speed 104.8 px/s; centre time 9.2%; 263 frames (11.3%) masked,
none left missing. Sensitivity (cutoffs 0.1 / 0.2 / 0.3 / 0.5): total distance 8,548 / 8,425 / 8,132 / 6,605 px.
Gaps longer than 10 frames stay missing (265 frames at cutoff 0.5).
