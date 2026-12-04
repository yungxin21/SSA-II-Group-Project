# Automatic Sunspot Identification, Classfication, and Analysis
This MATLAB program aims to identify individual sunspots and sunspot groups to then classify and analyse based on the intensitygram and magnetogram images of the Sun taken from the [Joint Science Operations Center (JSOC) website](http://jsoc.stanford.edu/ajax/lookdata.html), using data observed from the Solar Dynamics Observatory (SDO). Both images use the Helioseismic Magnetic Imager (HMI) to observe light intensities along a narrow band of wavelengths and line-of-sight (LOS) magnetic fields respectively.


## Current Progress
- limb darkness correction can be applied to a majority of the images of the Sun.
  - only issue is when sunspots are present at the center of the Sun.
- space-preserving coordinate transformation provides accurate individual sunspot sizes
- achieved relatively precise sunspot number identification using magnetograms for the past 11 years (1 Solar Cycle)
  - refer to report.tex
- sunspot groups and individuals already have their respective characteristics identified, only requiring file I/O.


## Current Goals
- re-evaluating coordinate transformation of the Sun for limb darkness correction **OR** adjusting limb darkness correction to the transformed image of the Sun.
- More accurate individual sunspot identification
- More accurate sunspot group identification, focusing on edge cases
  - looking to use alternative methods to identify groups, rather than using an elliptical fitting process
- Exporting both individual and group sunspot numbers to a .txt file (or any other suitable file for graphing) 
- Exporting sunspot characteristics into a legible file (most likely as an excel or a table in a .txt file)
- (?) prediction of future sunspots based on previous data
- (?) evaluating a k-value in the Wolf Sunspot Number formula based on ongoing data analysis
- refactoring code, ideally reducing to $\mathcal{O}(n^2)$ time or smaller.
- prompting for an index text file containing the names of all the images chosen.


## Dependencies
This algorithm requires MATLAB, preferably R2025a or later, and the following three toolboxes:
- curve fitting toolbox
- image processing toolbox
- statistics and machine learning toolbox


## Installation
1. Go to the "finalCodePatch" branch.
2. Download the MATLAB code, then extract and run. The code may require inputs in the command window.


