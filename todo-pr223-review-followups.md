# Follow-ups from the review of PR #223 (time slicing, settings editor, ROI pop-out)

The reviewer's comments on PR #223, made between 2026-11-10 and 2026-12-02 while testing the branch
`exp-review-november-2026` (#222, #223, #228, #229, #232, #233 together), each with a response and what is planned.
Nothing here holds up the merge of those pull requests: the reviewer approved them and asked for these next.

State of the code referred to: `exp-review-november-2026` at `8e94146`.

## Summary

| Item | Comment of | What | Kind | Planned in |
|---|---|---|---|---|
| T1 | 11-11, 11-25 | a time slice without beam stops the result | defect | PR A |
| T2 | 11-25 | legend of the time-slice plot: say the mid-point is in seconds | small | PR A |
| T3 | 11-25 | Time slicing tab: the same folder fields as the Batch tab | feature | PR A |
| T4 | 11-25 | a test that all windows together equal the unsliced reduction | test | PR A |
| L1 | 11-25 | any file browser freezes the launcher; Browse does not start at the path given | defect | PR B |
| L2 | 11-25 | Direct beam tab: a reset to defaults | feature | PR B |
| L3 | 12-02 | Settings tab: choosing the default value in a dropdown is not recorded | defect | PR B |
| L4 | 12-02 | Settings tab: values left at their default are saved as empty lists | to decide | PR B, after the decision |
| L5 | 12-02 | ROI pop-out: set the TOF or wavelength range there, and show the wavelength range | feature | PR C |
| L6 | 12-02 | "Estimate the peak": a wider band, from the run's metadata | later | not scheduled |
| F1 | 11-12 | time-slice plot: mid-point weighted by proton charge | later | not scheduled |
| F2 | 11-12 | names of slices made of discontinuous windows | later | not scheduled |
| F3 | 11-12 | remove `LambdaMinUse` and `LambdaMaxUse` from the config | later | not scheduled |
| D1 to D5 | 11-10 to 11-12 | answered or done in the reviewed branch | done | |

PR A (time slicing), PR B (launcher: dialogs, reset, dropdown) and PR C (ROI ranges) are independent of each other.
PR C needs the reviewer's choice among the options under L5 before it starts.

## Time slicing

### T1. A time slice without beam stops the result

> the time slices stop if there is no proton charge in a specific slice (raises a ValueError), and then doesn't
> process the remaining slices. This should show a warning but needs to be able to proceed through the rest of the
> reduction as per the prototype setup. (11-25; the same on 11-11 about `binary_processing`)

**Today.** `reduce_time_slices` and `reduce_time_list` do reduce and write every other slice. They then raise one
`ValueError` naming the slices that could not be reduced. The caller therefore gets no returned data and no kinetic
plot, and the Time slicing tab reports the run as failed.

**Plan.** A slice without proton charge or without events is skipped with a warning that names its window. The
call returns the slices it reduced and draws the plot from them. It raises only when no slice at all could be
reduced. The tab shows the warning and the plot. Test: a run with a beam-off gap in the middle, sliced so that one
window falls in the gap.

### T2. Legend: the mid-point is in seconds

**Today.** The label is `mid_point: 40.0`. **Plan.** `mid-point: 40.0 s`.

### T3. The Time slicing tab offers the folders the Batch tab offers

> I had a reduction run through in Batch where I specified the direct beam location [...] then if I try to run the
> same in the Time slicing it failed without going into the settings file and updating the direct beam path.

**Today.** `reduce_time_slices` and `reduce_time_list` take the raw-data folder and the output folder. The
direct-beam folder is read from the settings file and cannot be given. The tab has a settings file and an output
folder only.

**Plan.** Both calls take `override_params`, as `reduce_from_file` does, so any setting of the file can be replaced
for the call. The tab gets the Batch tab's three folder fields (raw data, direct beams, output) with the same
defaults and the same behaviour when left empty.

### T4. A test that all windows together equal the unsliced reduction

The difference first seen on 11-25 came from a wrong duration and is withdrawn; the reviewer asks that the check
exists as a test.

**Today.** `tests/unit/lr_reduction/test_time_slicing.py` checks that contiguous slices partition the run's events
and proton charge, and that no window is the whole run. It does not compare reduced reflectivity.

**Plan.** Add the reviewer's check as written: reduce a run unsliced, then with all its windows given as one entry
(`starts`/`stops` built from `duration / n`), and require the same R(Q).

## Launcher

### L1. A file browser freezes the launcher

> If the Browse is selected and then cancelled it freezes the whole GUI. [...] with further testing this seems to be
> a wider issue with anything that uses the pop-out file browser. [...] if a path is already provided, the Browse
> doesn't start navigation from there

**Today.** The Batch tabs ask Qt for its own file browser (`DontUseNativeDialog`). The Time slicing tab, the ROI
pop-out, the plot windows' save buttons, one of the Settings tab's four browsers and the older tabs ask for the
desktop's. That difference is the suspected cause on the analysis cluster's remote desktop; it has not been
reproduced yet. On 12-02 the reviewer reports the Settings tab usable again; whether the freeze is still there is to
be confirmed with them.

**Plan.** Reproduce on analysis.sns.gov. One function for every file browser of the launcher: Qt's own browser,
opened at the path the field holds (or its folder), never at the home folder when a path is given.

### L2. Direct beam tab: reset to defaults

> this now saves prior settings on relaunch which is helpful, but it now needs to have a reset to defaults option

**Today.** The tab's advanced dialog has "Reset defaults". The fields the tab itself now remembers have none.
**Plan.** A "Reset to defaults" button on the tab that restores every remembered field and shows the default values.

### L3. Choosing the default in a dropdown is not recorded

> if you try and select the default from the dropdown list, it doesn't select it as it is the same as the default,
> and remains pale and doesn't go into the settings.json file.

A defect. **Plan.** A value the user picks is the user's, whatever it equals: it is shown as set and saved.

### L4. Values left at their default are saved as empty lists

> When you then save out this settings file stay as empty arrays in the json file. In principle this should be ok as
> it will just use the defaults, but might make it harder to understand later (i.e. hidden defaults).

**To decide (reviewer).** Proposed: Save writes the value in force for every row of the angle table, default or
not, so that a settings file says what was used without knowing the defaults of the day. The cost: a file saved
today keeps today's defaults if they change later. The alternative keeps the empty lists and adds a key to the file that lists the
defaults in force when it was saved (JSON has no comments).

### L5. ROI pop-out: set the TOF or wavelength range there, and show the wavelength range

> you can only add the TOF (or lambda) range in the table of the main window and can't change it in the Select ROI
> pop-out [...] if the lambda range is selected this is not displayed anywhere in the ROI plots

**Plan, in two parts.**
1. The pop-out gets the range fields of the table (TOF min and max, wavelength min and max). Editing them moves
   the lines on the plot and is written back to the table on OK.
2. The wavelength range is drawn on the TOF plots as dashed lines, converted with the simple distance
   (wavelength = 3956 x TOF / distance), labelled as approximate.

**To decide (reviewer).** Whether one plot should also be offered with an approximate wavelength axis, or the
dashed lines are enough.

### L6. "Estimate the peak": a wider band, from the metadata

> A better job could be done from the meta data, equivalent to the calculation and plots generated in the CalcTheta
> of the main reduction. This is definitely a future improvement

Not scheduled. To start from the beam geometry that `useCalcTheta` computes.

## Later, noted by the reviewer

- **F1.** The time shown for a slice: the mean time weighted by proton charge instead of the middle of the window.
- **F2.** Names of slices whose windows are not contiguous.
- **F3.** `LambdaMinUse` and `LambdaMaxUse` were put into the config for the autoreduction's web report. With the
  start and stop times out of the config they can go too.

## Answered or done in the reviewed branch

- **D1 (11-10).** `read_run_end`, `final_windows` and `close_final_window` looked unused. They are called from
  `new_reduction_time_resolved.py`, as the reviewer then found.
- **D2 (11-11).** `json_to_config` raised on a key the config does not have. The loader now reads a file written
  by any version: such a key is skipped with a warning.
- **D3 (11-11).** The print of the number of events in a run. It is logged (`number events ...`) at level INFO;
  `LR_REDUCTION_LOG_LEVEL=INFO` shows it.
- **D4 (11-12).** Options A, B, B2 for the two config fields: option A was taken (the fields are not in the
  config). `reduce_from_file` with a `.json` or a `.dat`, and a config object given to `NR_Reduction`, are called
  as before; the time window is in the header of each output file.
- **D5 (11-12).** "a change in the default ROI for the direct beam x-pixel range that shouldn't be lost on merge":
  kept. `Direct_Beam.low_res` is `[50, 250]` in the reviewed branch, as set on 2026-11-03.
