# aimless release notes

lawless was forked from aimless 0.8.3. These are Phil Evans's release notes
for aimless up to the fork, newest first. Changes made in lawless are in the
[changelog](changelog.md).

**0.8.2**
: Made 'normalisation' of relative Bfactors more robust by excluding phi ranges with relatively few observations from the choice of the 'best' range (ie the one with the largest B, as Bs are mostly negative). The simple choice may be bad if there is a large gap in the run data (only with explicit run definition)

**0.8.1**
: Bug fix: normalisation was wrong for low resolution data, &gt; 3.0A, failed on Linux, apparently harmless on Mac. Ice ring options: alternative ring list, options to reject from final output, just for normalisation, or no ice ring test

**0.7.15**
: corrected reflection counts for case of run resolution limits without overall limit

**0.7.14**
: analysis of multiple datasets against reference, if given

**0.7.13**
: cosmetic change to cross-dataset graphs

**0.7.12**
: anisotropic normalisation for Emax test (by default), revised (simplified) Emax test, improvements for previously merged data, correlation of intensities between datasets

**0.7.11**
: allow change of weighting in outlier rejection (REJECT WEIGHT) and echo to logfile and XML

**0.7.9**
: make sure that outer XML block is closed by destructor of Output object, even after a crash. Change some operator definitions in scala_util from returning a reference

**0.7.8**
: improved treatment of (slightly) different cells for different crystals or datasets. Resolution cutoffs by run use the appropriate cell, but overall cutoff uses average cell. Optional unmerged output files preserve the distinct unit cells. Added CELL command to override all cells

**0.7.7**
: ONLYMERGE now switches off SDcorrection and outlier rejection by default, but honours explicit settings.

**0.7.6**
: Added PLOT NOXMR to suppress xmgr files. Fix for occasional ISYM error in unmerged output. Unmerged OUTPUT ORIGINAL option for original hkl, which can now be read back in (also to Pointless). UNMERGEDOUT command to give name for unmerged output. Record output options and filenames to XML.

**0.7.5**
: small fixes to bring in line with Pointless

**0.7.4**
: More robust normalisation for Emax test. Keep Emax outliers if most observations of a reflection are large. Normalisation still needs more work.

**0.7.3**
: Make it work when excluding 1st of multiple datasets. Make initial scaling more robust by using weighted mean(I). Do Emax test before outlier test. More robust normalisation; Emax rejection also tests I/sd(I) to avoid rejecting weak data in shells with small &lt;I&gt;.

**0.7.2**
: small fix to SD analysis table

**0.7.1**
: allow gaps in data if explicit runs are given (unless you give "initial minimum_overlap &gt; 0.0"). Improved analysis of secondary corrections

**0.7.0**
: REFINE REFERENCE option, for scaling to external reference intensities

**0.6.4**
: monitor deviant but kept observations in ROGUES file

**0.6.3**
: trap RESTORE with one parameter, turn on ONLYMERGE

**0.6.2**
: Bug fix for only one batch (eg from merged data)

**0.6.1**
: Group batches for analysis, see ANALYSIS GROUPBATCH. Improve SDCORRECTION SAMPLE, sample variances: compare individual propagated SDs with sample SDs. Limit Emax test to "reliable" resolution range (not very weak high resolution ranges, needs further improvement). Many variables converted from float to double. Chi^2 statistic against intensity, resolution and batch. Cumulative CC(1/2) vs. batch. Do the analysis even if scaling can't be done due to insufficient information in input reflection file (usually data that is already scaled eg in XSCALE)

**0.5.29**
: trap case of insufficient data with one rotation range, make dump/restore work for that case

**0.5.28**
: small format change in RunPairs to avoid column coalescence

**0.5.27**
: More accurate averaging of wavelengths

**0.5.26**
: REJECT EMAX 0.0 switches off Emax test. Big speed-up in SF calculation (cf Pointless)

**0.5.25**
: fix bug introduced in 0.5.24 which removed from the merged file I+ & I- if either were negative

**0.5.24**
: fix bug if different resolutions for different runs. Small bug fix in secondary beam scaling. Switch off secondary scaling in first pass, stabilises the scaling in some cases. Trap negative scales (shouldn't happen). Fixes to sample SDs (for high multiplicity), compare sample SD to propagated SD. Output secondary beam corrections to logfile and XML. Reset SdFac after first round scaling. Default SDCORRECTION SAME (instead of INDIVIDUAL)

**0.5.22, 23**
: Improved (ie corrected from version 0.5.18) detection of parts of data which do not have any scaling overlaps with other rotation ranges, see INITIAL MINIMUM_OVERLAP & MAXIMUM_GAP. Some changes to resolution limit determination

**0.5.21**
: if XMLOUT is assigned on the command line, open it early so that syntax errors get added

**0.5.19**
: add resolution limit at I/sd &gt; 2 for Frank von Delft

**0.5.18**
: Some changes to improve robustness for low multiplicity, mainly for small molecule data. No scaling if multiplicity is too low. Added INITIAL MINIMUM_MULTIPLICITY option. Changes to choice of observations for scaling and SD optimisation. Trap negative secondary scales. Correct derivatives in TIEs (doesn't make much difference)

**0.5.17**
: Bug fix to error and warning printing

**0.5.16**
: improved the robustness of SDcorrection refinement with a few fulls. REJECT NONE option. Option to accept XDS "misfits" (outliers) (KEEP MISFIT)

**0.5.15**
: bug fix in run pair correlations. Fix to XML for multiple datasets

**0.5.14**
: bug fix in Rmerge(batch), was double counting. Change to expect stdin input unless "--no-input" given on command line. Added "descriptions" to graphs, for ccp4i2.

**0.5.13**
: fix memory leak in resolution calculation

**0.5.10, 11, 12**
: bug fix in setting spherical harmonic orders. Keep empty batches in unmerged file output. Bug fix in scaling one lattice from multilattice data

**0.5.9**
: bug fix to allow ABSORPTION &lt;lmax&gt; to work. Fix for restore problem with variances & tiles

**0.5.8**
: bug fix for case SCALES CONSTANT BROTATION with one run (not sensible anyway). Also fixed bug when there are different resolution limits for different datasets

**0.5.7**
: minor bug fix to resolution tables

**0.5.6**
: bug fix for SCALE CONSTANT with more than one run

**0.5.5**
: bug fix in radiation damage analysis. Rescale Scalepack output if intensities are small

**0.5.4**
: bug fix for Sca output with one of I+ or I- missing

**0.5.3**
: fix save/restore bug for BFACTOR OFF

**0.5.2**
: bug fix for already merged data. Fix long-standing rare bug in hash table

**0.5.1**
: "improved" SD correction refinement. Added [UN]LINK commands, improved default linking

**0.4.10**
: add SD analysis graph to XML

**0.4.8, 9**
: improved robustness of maximum resolution curve fit

**0.4.7**
: better trap for no data in SDCORRECTION refinement

**0.4.5, 6**
: fill in missing IPR columns from I, shouldn't normally happen

**0.4.2, 3, 4**
: Bug fixes. Unmerged SCA files written with corrected symmetry translations

**0.4.1**
: Inflate sd(I) using estimated parameter errors from inverse normal matrix (see USESDPARAMETER). Fixed bug in TILE correction. Added curve fit for maximum resolution estimation

**0.3.11**
: Fixed nasty bug from XDS-&gt;Pointless giving Assertion failed: (sd &gt; 0.0), function Average

**0.3.10**
: Bug fixes. Also restrict run-run correlations to &lt; 200 runs.

**0.3.9**
: Added matrix of run-run cross-correlations

**0.3.8**
: bug fixes to make EXCLUDE BATCH &lt;range&gt; option work

**0.3.7**
: Bug fixes for unusual case of runs with all fulls and no fulls. Options for XFEL data: SDCORRECTION SAMPLESD; Rsplit. Bug fixes for Batch scaling with rejected batches. REJECT BATCH option for batch scaling

**0.3.6**
: Fix bug with explicit RUN definitions.

**0.3.4, 5**
: remove debug print for self-overlaps. Pick up number of parts for previously summed partials (MPART column from Feckless), for partial bias analysis

**0.3.3**
: fixed save/restore for TILE correction. Fixed reading of SDcorrection parameters

**0.3.2**
: more corrections to multilattice handling (mapping lattice number to run number for scaling)

**0.3.1**
: optional reference data for analysis of agreement by batch, either as structure factors (or intensities) HKLREF,LABREF, or coordinates (XYZIN)

**0.2.20**
: fix bug for single B-factor/run

**0.2.18, 19**
: updates from Pointless for multiple lattices. Corrected calculation of anomalous multiplicity

**0.2.17**
: fix bug in setting same resolution bin widths for multiple datasets when NBINS is set

**0.2.16**
: message for std::bad_alloc, running out of memory

**0.2.15**
: fix to XML graphs (for ccp4i2)

**0.2.14**
: fix to correctly append to MTZ history

**0.2.13**
: activate writing spacegroup confidence. Reflection status flags cleared before outlier checks

**0.2.12**
: fix bug in reading multilattice files

**0.2.10**
: small bug fix in radiation damage analysis

**0.2.9**
: fix for Batch scaling if no phi range information

**0.2.8**
: XML changes for I2 report. Change automatic anomalous thresholds, always output anom statistics

**0.2.7**
: Bug fix in XML if no orientation data (ROGUEPLOT)

**0.2.6**
: Fix to output multilattice overlaps. Added radiation damage analysis as in CHEF, for Graeme Winter

**0.2.5**
: Fix so that BINS RESOLUTION works

**0.2.4**
: Bug for XDS data, was omitting reflections with FRACTIONCALC (derived from IPEAK) &lt; 0.95, leading to incompleteness

**0.2.3**
: Now does reject and record Emax outliers properly (though work is continuing on improving this). Fixed small bug in analyseoverlaps.

**0.2.2**
: fixed bug in Bdecay plot when batches omitted. Explicit Xrange for XML batch plots. No ROGUEPLOT if no orientation data. List overlaps in ROGUES file

**0.2.1**
: some major reorganisations. Added XML output. SCALES TILE option. Handling of multilattice data. SDCORRECTION SIMILAR

**0.1.30**
: allow TIE with negative sd to turn off tie, as documented. Also fixed bug in ABSORPTION

**0.1.29**
: small change to Result table to work with Baubles arcane (and undocumented) rules for Magic Tables

**0.1.28**
: bug fix in "sdcorrection same"

**0.1.27**
: bug fix in minimizer which sometimes affected the case with just 2 parameters

**0.1.26**
: Default to "scales secondary"

**0.1.25**
: omit sigI&lt;=0, process REJECT command properly, small bug fix in smoothed Bfactors

**0.1.24**
: small bug fix in printing batch tables with multiple datasets

**0.1.22, 23**
: INITIAL UNITY option. In tables, print batches with no observations but not rejected batches. Put title into output file. Fix initial scale bug with 3 scales

**0.1.21**
: corrections to ROGUEPLOT, ice rings were in wrong place (by a factor of wavelength)

**0.1.20**
: made sdcorrection refinement more robust to low multiplicity. If anomalous off (or no anomalous detected), statistics are now printed over all I+ I- together. Reject large negative observations (default E &lt; -5)

**0.1.19**
: preliminary addition of spg_confience(status). Bug fix from valgrind (from Marcin)

**0.1.18**
: changed tablegraph to fix compilation problem (va_start)

**0.1.17**
: bug fix in outlier rejection, problem with large variances leading to inconsistencies in Rogues file and some over-rejection

**0.1.16**
: made SDcorrection refinement more robust

**0.1.14, 15**
: various bug fixes (including memory leaks), fixed autorun generation, improved SD correction for large anomalous, constrain cell to lattice group, etc

**0.1.12**
: Half-dataset CC labelled as "CC(1/2)"

**0.1.11**
: Small bug fixes

**0.1.9**
: autodetect anomalous. Plot Rmeas for each run

**0.1.7**
: fix for SCALES CONSTANT from XSCALE

**0.1.6**
: anisotropy analysis against planes in trigonal, hexagonal and tetragonal systems (inlcuding rhombohedral axes), principal anisotropic axes in monoclinic and triclinic, cone analyses weighted according to cos(AngleFromPrincipalDirection). Fixed cases where multiple datasets have different resolution limits

**0.1.4, 5**
: more fixes for multiple datasets, dump/restore. OUTPUT UNMERGED SPLIT is default

**0.1.3**
: More "resolution run"bug fixes

**0.1.2**
: REFINE PARALLEL option (thanks to Ronan Keegan). Fixed bug in "resolution run" options

**0.1.1**
: fixed bugs in writing ROGUES file; introduced HKLOUTUNMERGED etc filename specifiers; cleaned up Unmerged output; added Rfull to tables

**0.1.0**
: fixed some bugs found by cppcheck and valgrind

**0.0.16**
: fixed small bug in INTENSITIES COMBINE optimisation

**0.0.15**
: if run definitions are given explicitly, then unspecified batches are excluded

**0.0.14**
: Added optimisation for INTENSITIES COMBINE, for Mosflm data. This is now the default
