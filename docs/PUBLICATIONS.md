# Publications on functional connectivity density

The method papers that define local and global functional connectivity density
(FCD), and the studies from the Laboratory of Precision Psychiatry that used
FCD mapping. The laboratory's studies were found by title in its publication
list (<https://precisionpsychiatry.org/publications/>) on 25 December 2026;
others that used FCD without naming it in the title may be missing.

All five papers were read in full text on PubMed Central, and their DOIs
resolve to the titles given (checked with PubMed and scite).

## The method

| Paper | What it defines | Settings stated in the paper |
|---|---|---|
| Tomasi D, Volkow ND. Functional connectivity density mapping. *Proc Natl Acad Sci U S A*. 2010;107(21):9885-9890. [doi:10.1073/pnas.1001414107](https://doi.org/10.1073/pnas.1001414107). PMID 20457896 | Local FCD: the number of functional connections of a voxel within its local cluster | Pearson correlation above 0.6; voxels with a temporal signal-to-noise ratio below 50 left out; band-pass 0.01-0.10 Hz; 3 mm voxels; maps smoothed (8 mm) after the computation; maps of a site scaled by the site's mean |
| Tomasi D, Volkow ND. Functional connectivity hubs in the human brain. *Neuroimage*. 2011;57(3):908-917. [doi:10.1016/j.neuroimage.2011.05.024](https://doi.org/10.1016/j.neuroimage.2011.05.024). PMID 21609769 | Global FCD: the number of connections between a voxel and all other voxels. Restates the growing algorithm of local FCD | Correlation above 0.6 for both; a candidate voxel is tested against the starting voxel; growth stops when no neighbour can be added; all 57,713 brain voxels at 3 mm; global signal normalised |
| Tomasi D, Volkow ND. Aging and functional brain networks. *Mol Psychiatry*. 2012;17(5):549-558. [doi:10.1038/mp.2011.81](https://doi.org/10.1038/mp.2011.81). PMID 21727896 | Short-range FCD (the local FCD) and long-range FCD (global minus local) | As above; short- and long-range maps smoothed and normalised to their average over the whole brain |

A one-page item in the same issue, "Functional connectivity density and the
aging brain" (*Mol Psychiatry*. 2012;17(5):471.
[doi:10.1038/mp.2012.27](https://doi.org/10.1038/mp.2012.27)), points to the
third paper; the methods are in the paper itself.

None of the three papers says which voxels count as adjacent (those that share
a face, an edge or a corner), or whether the starting voxel is counted in the
local FCD. The choices made in this toolbox are in [METHODS.md](METHODS.md).

## Studies from the laboratory

| Paper | Data | FCD analysis as described in the paper |
|---|---|---|
| Lan CC, Tsai SJ, Huang CC, Wang YH, Chen TR, Yeh HL, Liu ME, Lin CP, Yang AC. Functional Connectivity Density Mapping of Depressive Symptoms and Loneliness in Non-Demented Elderly Male. *Front Aging Neurosci*. 2015;7:251. [doi:10.3389/fnagi.2015.00251](https://doi.org/10.3389/fnagi.2015.00251). PMID 26793101 | Resting-state fMRI, TR 2.5 s, 195 volumes analysed, resampled to 3 mm voxels in MNI space | Short-range (local), global and long-range (global minus short-range) FCD at a correlation above 0.6, among grey-matter voxels. Filter 0.01-0.08 Hz; head motion, white-matter and cerebrospinal-fluid signals regressed out; no global signal regression. Short- and long-range maps divided by the whole-brain mean, then smoothed with an 8-mm kernel |
| Yang AC, Tsai SJ, Liu ME, Huang CC, Lin CP. The Association of Aging with White Matter Integrity and Functional Connectivity Hubs. *Front Aging Neurosci*. 2016;8:143. [doi:10.3389/fnagi.2016.00143](https://doi.org/10.3389/fnagi.2016.00143). PMID 27378915 | Resting-state fMRI, TR 2.5 s, 195 volumes analysed, resampled to 3 mm voxels in MNI space | The same definitions and preprocessing. The paper notes that the global signal was deliberately not regressed out, unlike in the work of Tomasi and Volkow |

Neither paper names the software with which FCD was computed. Neither used
this toolbox, which was released afterwards; how it differs from the
laboratory's earlier scripts is described in section 9 of
[METHODS.md](METHODS.md).

## Conventions of these studies and how to follow them here

| Setting | Value | In this toolbox |
|---|---|---|
| Correlation threshold | above 0.6 | default |
| Voxels analysed | grey matter | give a grey-matter mask |
| Local (short-range) FCD | growth from each voxel until no neighbour can be added | `fcd_local` |
| Global FCD | connections with all other grey-matter voxels | `fcd_global` |
| Long-range FCD | global minus local | subtract the two maps |
| Normalisation | each map divided by its mean over the brain | `'Normalize', true` in `fcd_nifti`, or divide by the mean over the mask |
| Smoothing | 8 mm, after the FCD computation | not part of the toolbox |
