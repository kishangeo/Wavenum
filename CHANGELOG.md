# Changelog

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

## 0.19.0 (2026-12-31)

New:

- RELAB minerals (reflectance): 673 more spectra and 88 more names, now 3,250 spectra and 296 names. They include copiapite (22), saponite, halloysite, voltaite, romerite, hectorite, chrysotile and hydrated chlorides, nitrates and perchlorates, several of them important for Mars. Samples that RELAB lists only by a number now have the name from RELAB's own classification. Mixed, treated or doubtful samples stay out, as do 17 whose spectrum shows another mineral than the label.
- With them, the right mineral came first for 61 % of 270 USGS spectra, each searched without its own sample (59 % before), and a related mineral for 78 % (74 % before). For 270 RELAB spectra nothing changed (53 %).

Fixed:

- Three pigeonite standards in the RELAB library had been heated and are left out.
- Mineral ID now also counts copiapite and its varieties, ferrosaponite, fassaite and scapolite as related minerals.

## 0.18.1 (2026-12-31)

Fixed:

- RELAB minerals (reflectance): 48 spectra had a name that was too short or wrong. Salts were listed as an element (lead sulfate as lead, sodium nitrate as sodium), a beidellite as silver, and named pyroxenes and olivines only as their group (now augite, hedenbergite, forsterite, fayalite and others). 30 spectra whose name RELAB itself doubts, or whose sample holds a second mineral, are left out; 12 beidellite spectra are new.
- Manual: the accuracy for RELAB minerals is now measured with all 2,075 spectra that can be tested, no longer with 300 drawn at random. The right mineral comes first for 64 %, not 67 %.

## 0.18.0 (2026-12-30)

New:

- Mineral ID says how often a match like the first one was right in tests ("right in about 8 of 10 tests"), from its score and its lead over the next mineral. Measured with 942 Raman, 602 FTIR and 800 reflectance spectra and 995 XRD patterns, 695 of them measured. The **Weak match** note now follows this figure (fewer than 4 of 10). The table of **Identify all** and its CSV give it too.
- Mineral ID names the mineral group (pyroxene, garnet, calcite and 36 others) when the first candidates belong to one, with its own figure: right in 92 % of 305 Raman and 99 % of 203 FTIR searches where it was given.
- **Weight percent for XRD mixtures.** The mixture search now gives the amounts as estimated weight percent (≈wt%) instead of shares of the peak heights. Every calculated pattern in the library carries its reference intensity ratio (I/I corundum), worked out from the crystal structure. In 229 simulated mixtures of two minerals the estimate was off by 5 percentage points in the median and by less than 14 in 9 of 10 cases (14 and 32 for the peak heights). In weighed mixtures of the IUCr round robin (corundum, fluorite, zincite) all 18 amounts were within 1 percentage point; with grains lying flat or strong differences in absorption the error was up to 23 points. It is an estimate; use a Rietveld refinement for exact amounts.
- **Reflectance of rocks and soils.** Mineral ID can now search the hydration bands only (1.7–2.6 µm; clays, sulfates, carbonates). In 73 mixtures of Mars simulant soil, half were named correctly from about 14 % of the added mineral on; divided by the same soil and searched this way, from about 4 % on. The manual says when dividing by plain ground helps and when it gives false names. In 562 laboratory mixtures the first mineral was in the sample for 69 %.
- Bruker `.raw` (versions 1.01 and 4) and `.brml` and Rigaku `.rasx` files open directly. A `.brml` with two-dimensional detector frames gives a note on how to export it.
- Philips PC-APD `.rd` and GSAS files (`.gss`, `.gsa`, `.fxye`) open. Before, GSAS files opened as a table of 20 columns that made no sense.
- Old-format Galactic `.spc` and PerkinElmer `.sp` files open.
- Windows installer for ARM PCs, and the MSIX package on the release page.
- Desktop app: updates are installed without leaving the app, for copies from the Microsoft Store too (through the Store's own service; before, the Store or the website opened). A window offers Download and install, What's new and Later.

Improved:

- **XRD search tested with 695 measured patterns** of 428 minerals (RRUFF): the right mineral comes first for 85 % (82 % in 0.17.0) and among the first ten for 96 %. It now allows for platy minerals such as micas and talc, whose grains lie flat and make the layer lines too strong, gives weak lines more weight, and leaves out frozen gases such as nitrogen and xenon unless **Measured under pressure or heating** is ticked.
- The XRD search is faster with the same results: a pattern takes about 0.1 s instead of 1.4 s in the Windows app and 0.6 s instead of 1.1 s in the web version; with the mixture search the web version needs half the time too.
- **Cross-technique ID** ranks better: the right mineral came first for 88 % instead of 87 % with Raman and FTIR, 93 % instead of 91 % with Raman and XRD, 94 % instead of 93 % with FTIR and XRD, and 94 % instead of 90 % with all three (139 minerals, 278 tests). It now names the spectra it used, uses the visible ones, says how often such a first mineral was right, and warns when the spectra do not point to one mineral (found for 97 % or more of spectra of different minerals).
- The digitizer follows a curve instead of averaging everything of its colour. One click on the curve is enough for black figures with a frame, peak labels, noise, grid lines or several stacked curves; further clicks correct the trace. In 265 figures drawn from known spectra, 75 of them with a grid, one click gave a trace on the line over more than 95 % of its width in 261; a second click where the trace strays brought it to 263. Axis clicks move to the tick, TIFF pictures open, figures without numbers on the y axis work, PDF pages are read at twice the resolution, reversed axes are handled. A picture dropped in the window or pasted with Ctrl+V, such as a screenshot of a figure, opens in the digitizer.
- Mineral ID for Raman leaves out references that cannot point to a mineral: two of miersite that show no band, and the rare-earth glass standards (GlassDy and others). They came first for raw spectra with a remaining background. In 272 raw RRUFF spectra of specimens that are not in the libraries, the right mineral came among the first three for 75 % instead of 73 %.
- Polytypes such as muscovite-2M1 and muscovite-3T count as one mineral in the match list, in mixtures and in the library search.
- Diffractometer files and CIF files switch to the XRD workspace by themselves.
- The results of Mineral ID stay when you switch to another technique and come back.
- A sign over the plot shows when a spectrum is being processed, and the buttons above the plot fit in one row on smaller screens.

Fixed:

- The X-ray wavelength is read from Bruker, Rigaku and PANalytical files (and `.xy` files saved by DIFFRAC.EVA) and kept with each pattern. Before, a cobalt pattern was searched as copper unless the tube was chosen by hand, and none of 100 test patterns was identified. Any wavelength can be typed (synchrotron), Ag Kα is in the list, reference lines are drawn narrower for short wavelengths, and CIF files and library references are drawn for the radiation in use.
- The XRD search compares only the range that the references cover (4 to 90° for Cu Kα). Before, peaks beyond 90° counted as unexplained: in a weighed mixture measured to 150°, 20 % magnetite was missed.
- A pattern without sharp peaks, as of glass, is now called amorphous. Before, silica glass was reported as a mixture of three minerals. None of 700 measured mineral patterns is called amorphous.

## 0.17.0 (2026-12-29)

Changed:

- The mixture search for XRD reports a second phase more often when there is one. In a test with 200 simulated patterns of two common minerals, 93 % were reported as mixtures at 60:40 (86 % before) and 47 % at 85:15 (40 % before); pure patterns wrongly reported as mixtures rose from 4 % to 5 %.
- The mixture search for XRD finds a weak second phase more often. In the same test at 85:15, both minerals were named in 51 % of the patterns (46 % before), and were named or listed under the alternatives in 64 % (57 % before). At 60:40 little changed (63 %; 78 % with the alternatives).
- Old and new names of the same rare-earth mineral, such as monazite and monazite-(Ce) or xenotime and xenotime-(Y), count as one mineral in the match list, in mixtures and in the library search.
- Mineral ID for FTIR ignores the first and last point of a spectrum. A third of the RRUFF infrared files begin or end with a zero that was not measured, and opaque minerals without bands, such as siegenite, then came first for unrelated minerals. In a test with 549 RRUFF spectra, the specimen itself left out, the right mineral came first in 82 % (79 % before), and with the baseline removed in 81 % (77 % before); for 75 KBr spectra of the Kimmel Center in 67 % (61 % before).
- Mineral ID for reflectance (VNIR) is more accurate. It now compares the square root of the band depths, so weak bands count too, and the slopes of the bands, and no longer gives weight to band positions. In a test with 300 USGS spectra, the sample itself left out, the right mineral came first in 61 % (54 % before); for 300 RELAB mineral spectra searched in the USGS library in 67 % (53 % before). The notes for weak matches (under 85 %) and close calls (within 3 points) follow these tests.
- The mixture search for Raman no longer takes noise for a second mineral: twice the noise level is taken off before the search. In a test with noisy spectra from other laboratories (signal-to-noise ratio 10), 4 % of the pure spectra were reported as mixtures (35 % before) and both minerals of a 60:40 mixture were named in 10 % (0 % before; 50 spectra of each kind). For clean spectra the results are about the same.
- The mixture search for FTIR is more accurate: bands above 1800 cm⁻¹ (water, organic traces) count less, as in the search for a single mineral. In a test with 150 calculated mixtures (60:40) of two RRUFF spectra, the specimens themselves left out, both minerals were named in 52 % (45 % before) and named or listed as alternatives in 71 % (59 % before); 79 % were reported as mixtures (67 % before), and only 9 % of the pure spectra (17 % before).
- Mineral ID for Raman: a mineral goes up the list, by 1.5 points at most, when several of its references fit nearly as well as the best one. The scores do not change. In a test with 324 labelled spectra of shocked meteorites the right mineral came first in 52.5 % (48.5 % before). Common minerals now go before a rarer one that scores up to 4 points more (before: 2); with both changes it is 53.7 %. In 500 RRUFF spectra, the specimen itself left out, it is 80.0 % (79.4 % before).
- Mineral ID for Raman gives the slopes of the bands more weight: the default weights are now 0.1, 0.8 and 0.1 (cosine, slopes, peaks; before 0.4, 0.4 and 0.2). The right mineral then comes first in 56.5 % of the 324 spectra of shocked meteorites (53.7 % with the old weights), in 78.0 % of 118 spectra from other laboratories (74.6 %) and in 82.8 % of 250 RRUFF spectra (82.0 %). With noise added to the spectra from other laboratories it does so in 65 % (51 %) at a signal-to-noise ratio of 10 and in 43 % (29 %) at 5. Scores are lower than in earlier versions, most of all for noisy or mixed spectra.
- The **Weak match** note for Raman (now under 60 %) and reflectance (under 85 %) now gives the odds measured at these limits: right about 1 time in 3 and 1 time in 4. The manual named another limit for Raman.
- The manual gives new figures for meteorite classes from reflectance: the right class first for 48 % of 577 spectra of 29 classes, other samples of the same meteorite left out.
- RELAB meteorites: 28 spectra listed only as Martian meteorite now carry their class (shergottite, orthopyroxenite, regolith breccia) and the name of the meteorite. One of them, LAP 04840, is an R chondrite.
- A close call in XRD now says that minerals of the same structure, such as augite and diopside, have nearly the same pattern, and that the elements measured decide.

## 0.16.0 (2026-12-25)

Fixed:

- Long file names no longer run off the edge of the plot on a phone: the legend shortens them in the middle. Exported figures keep the full name.

New:

- **Identify all** in Mineral ID searches every open spectrum of the technique and lists the best match of each in one table: a count per mineral, possible mixtures, and notes on weak matches and close calls. Click a row for its candidates and plot, or save the table as .csv.
- The mirror plot shows your spectrum as it was compared, with the background removed, so weak bands on strong fluorescence can be seen next to the reference. The legend says so, and your data stay as they are.
- The plot shows the result of a mixture search: your spectrum above, the fit below, one colour per mineral, so you can see which bands each mineral explains. The panel opens at this result, a shift against the reference is given with each mineral, and the saved .csv names the mixture.

Improved:

- Mixture search for Raman gives fewer false alarms: a mineral with only one or two strong bands, which can explain any leftover signal, now needs more support. In a test with 176 pure spectra from other laboratories, 10 % were reported as mixtures instead of 14 %; of 313 two-mineral mixtures, 84 % were noticed (before: 86 %).
- Mineral ID treats different names of one mineral as one: barite and baryte, sulfur and sulphur, AllaniteCe and Allanite-(Ce), Brucite and Brucite (deuterated). It is listed once, which leaves room for other candidates, and Browse library finds it under either name.
- Comparing techniques (Raman with XRD, for example) now recognises such a mineral in both. Before, barite found by Raman and baryte found by XRD did not count as agreement.
- **Meteorite minerals only** no longer leaves out references written as Baryte, Sulphur, Cementite or Apatite-(CaF), and common minerals are recognised under these names too.
- Mineral ID for FTIR is much more accurate. As for Raman, the search now compares the square root of the intensity and the slopes, and a reference may move by up to the peak tolerance. Bands above 1800 cm⁻¹ count less, because adsorbed water and organic traces have bands there. In a test with 549 RRUFF spectra, without references of the same specimen, the right mineral came first for 79 % instead of 65 %; for 75 KBr spectra from another laboratory, for 61 % instead of 32 %. Scores differ from those of earlier versions, and the default weights for FTIR are now 0.4, 0.6 and 0.
- Mineral ID for FTIR: the automatic baseline follows broad bands less. In a test with 90 mixtures of two spectra, both minerals were named for 52 % instead of 46 %.
- Mineral ID for XRD allows for a zero-point error: the lines of a reference may move by up to 0.2° 2θ, and the shift is shown. In a test with 160 calculated patterns, each searched without its own structure, the right mineral came first for 81 % instead of 34 % with an error of 0.2°, for 82 % instead of 69 % with 0.1°, and for 81 % instead of 78 % without an error.
- On the website, the XRD search is about four times faster.
- Mineral ID for XRD: the **Weak match** note appears for scores below 75 (before: 65), and the **Close call** note when another mineral scores within 3 points (before: 2; the same now holds for FTIR). In a test with 600 calculated patterns, the first match was right in only 12 % and 36 % of such cases.

## 0.15.1 (2026-12-24)

New:

- Mineral ID for XRD: **Measured under pressure or heating** also searches all structures determined under pressure or at high temperature, for patterns from a diamond anvil cell, press or furnace. In a test with 100 calculated patterns of such structures the right mineral came first for 72 % instead of 35 %.

Fixed:

- Digitizer: a click on a thin curve in a small window could pick the pale edge of the line and trace the background. The strongest colour next to the click is now taken.
- Web version run on your own computer: "Cannot reach the Wavenum server" could appear after a pause of a few seconds, most often in Safari.

Changed:

- An installer or MSIX package can no longer contain libraries you imported yourself. The Store package now also has a version for Windows on ARM.

## 0.15.0 (2026-12-24)

New:

- Maps: **Unmix into components** describes every pixel as a sum of a few component spectra (non-negative matrix factorisation), for pixels that hold more than one mineral. It adds a map of the share of each component and a map of the misfit relative to the noise, and sends the component spectra to the workspace for identification. For Raman maps a curved background removes fluorescence first, and a note marks components that are probably background or nearly alike. Pixels without signal stay empty.
- Peaks: **Choose profile and number of peaks** compares the three profiles, adds bands that the residual shows and removes peaks that the data do not need, by the Bayesian information criterion. It allows for smoothed data.
- Mineral ID: **Look for a mixture** finds up to four minerals (before: two) and stops when another one no longer helps. It lists minerals that fit nearly as well, and other combinations. In tests with mixtures of one to four Raman spectra from other laboratories, about 6 of 10 minerals named were present.
- Mineral ID for XRD: **Look for a mixture** finds up to four phases in a powder pattern. In 72 simulated patterns of two to four minerals it found 72 % of them; the best matches of the plain list held 45 %.
- Mineral ID: **Meteorite minerals only** limits the search to about 340 minerals known from meteorites (after Rubin and Ma 2017) and to your own libraries. In a test with 371 measured spectra of shocked meteorites, the right mineral came first for 50 % instead of 44 %, and was among the first five for 70 % instead of 59 %.
- Mineral ID: **Elements in the sample** limits the search to minerals made of the elements you enter, e.g. from EDS. In a test with 294 RRUFF spectra, the right mineral came first for 85 % instead of 77 %.

Improved:

- Mineral ID of Raman spectra with strong fluorescence: the background taken off for the search now follows it. In a test with 90 RRUFF spectra, without references of the same sample, the right mineral came first in 69 % instead of 23 % of the cases with fluorescence 10 times as strong as the bands (point spacing 2 cm⁻¹), and in 68 % instead of 2 % at 40 times (without fluorescence 71 % instead of 66 %; these figures include the new scoring below). The same background is offered under Preprocess → Baseline correction as **Fluorescence**.
- Mineral ID of Raman spectra is more accurate, above all for noisy spectra. The search compares the square root of the intensity, so that weak bands count too, and the slopes, which ignore what is left of the background. Against spectra of other samples in the RRUFF libraries, the right mineral came first for 72 % instead of 67 % of 112 spectra from other laboratories; with noise of a tenth of the strongest band, for 45 % instead of 20 %. Scores differ from those of earlier versions, and the default weights for Raman are now 0.4, 0.4 and 0.2.
- Mineral ID of Raman spectra ignores cosmic-ray spikes. In a test with 222 spectra with 2 % noise and three spikes each, the right mineral came first for 74 % instead of 45 % (without spikes: 76 %).
- **Cosmic-ray despike** also removes the part of a spike that spills into the next point, and works on data stored in coarse steps. In simulated tests it left 2 % of the large spikes instead of 60 to 80 %, and sharp real bands are protected.
- Mineral ID for XRD: 3,520 of the 14,343 references are structures above 0.5 GPa or 450 K or from theory. Their names now show the condition, and they are searched only for minerals without an ordinary entry. Before, a compressed quartz could match peaks that are not quartz.
- Mineral ID for XRD: the mixture search prefers minerals with several reflections in the measured range over those with one or two, and a note says when the range is too short for reliable names.
- Mineral ID: in Raman and XRD searches, about 250 common minerals are listed before a rarer one that scores up to 2 points more; the scores do not change. In a test with 203 Raman spectra of common minerals, the right one came first for 84 % instead of 82 %, and 209 spectra of rarer minerals were identified as well as before.
- Mineral ID: for Raman, the **Close call** note appears when another mineral scores within 3 points (before: 2).
- Mineral ID of Raman spectra allows for calibration shifts: a reference may move by up to the peak tolerance, and the shift is shown. In a test with 112 spectra from other laboratories, the right mineral came first for 75 % instead of 72 %.
- In FTIR, the mixture search names both minerals in 27 instead of 10 of 50 mixtures of two RRUFF spectra.
- Mineral ID says when a reference covers only part of the spectrum, so that strong bands beyond its ends were not compared.
- Peak fits start from three sets of widths and keep the best. In 730 simulated spectra with up to 8 overlapping peaks, the fit missed the best solution in 3 % of the cases instead of 16 %. Fits of such spectra can therefore differ from those of earlier versions.
- On the website, peak fits are about 20 times faster.
- Map classes use the whole spectrum unless a range is given. Before, they used the range x₁–x₂ of the band maps, which by default covers only a fifth of the spectrum.
- Map classes of Raman maps follow the minerals also when there is fluorescence: the background is removed first. In simulated maps with fluorescence as strong as the bands, all pixels now get the right class instead of 39 %. Classes of Raman maps can therefore differ from those of earlier versions.

Fixed:

- On the website, a peak fit could fail with a server error when another fit ran at the same moment.
- Two marks very close together no longer spoil a fit. Marks on bands that point down, and a region outside the data, now give a clear message instead of a meaningless result.

## 0.14.0 (2026-12-23)

New:

- Reflectance spectra (VNIR, 0.35–4 µm) for remote sensing and planetary data: continuum removal, 1 and 2 µm olivine and pyroxene bands with band area ratio, ordinary-chondrite mineralogy (Dunn et al. 2010), one CSV for all visible spectra, and identification by band depth.
- Mössbauer spectra (⁵⁷Fe): fits of singlets, doublets and sextets with standard errors, start values for the usual minerals, a note on sites that are not found, not significant or stuck at a limit, and a search against 235 Mars rover spectra.
- ENVI image cubes open as maps (CRISM, Moon Mineralogy Mapper, Chandrayaan-2 IIRS, airborne), with band depth and 1/2 µm band maps. ENVI spectral libraries and ASD spectrometer files open too.
- Reference libraries: USGS Spectral Library 7 minerals (1,266), RELAB minerals, meteorites and lunar samples (5,223), CRISM type spectra (31), the Moon from orbit (242 spectra of 49 places) and Mars rover Mössbauer spectra (235).
- Mineral ID: a note marks a weak match (best score under 80 %, for XRD under 65 %). The library search also finds sample numbers, meteorites and places.
- Arithmetic can divide one spectrum by another, for example an orbital spectrum by a neutral one.
- One CSV for all visible spectra also for the peak tables, H₂O contents, carbon D/G bands with their thermometers, and olivine Fo.
- Peak fits give standard errors for position, intensity, FWHM and area, in the table and the CSV.
- PCA loadings can be saved as CSV, and the scores file names the explained variance.
- Undo reverts "Batch apply to all" in one step.
- Linux and macOS can be built from the source, with instructions in DESKTOP.md.

Corrected:

- UXD files with several ranges were joined on a wrong axis; UXD, RAS, XRDML and JCAMP files with several scans now open the first one and say so.
- XRDML counts are corrected for the beam attenuator; JCAMP spectra in µm are converted to cm⁻¹; maps in long tables with missing points stay aligned.
- Example maps load under their own technique. Peak settings and Monte Carlo results stay when you change tabs, and a fit made before a processing change is dropped.
- Figures exported as PDF: cm⁻¹, 2θ, minus signs, superscripts, subscripts and Greek letters were written as wrong characters (cm{¹, 2¸). Please export such figures again. Courier New is used when chosen, and characters a PDF cannot hold give a message.
- PDF figures no longer name the author of Wavenum as the author of the figure.
- Exported figures: the lowest pixels of the x-axis title could be cut off.
- New spectra take a colour that is still free, and fitted Mössbauer sites never have the colour of the spectrum.
- Digitizer: PDF pages open in Safari and in a background tab.
- Maps: opening a pixel spectrum no longer hides the bottom of the map, and k-means class spectra have the colour of their class on the map.
- The window and header fit small screens.

## 0.13.5 (2026-12-22)

Corrected results (please repeat affected work done with 0.13.4 or earlier):

- Decimal-comma files whose header contains a full stop (e.g. a date) were read as two columns (100,5 became 100 and 5).
- Derivatives and peak widths are right on unevenly spaced x axes.
- XRD d-spacings follow the selected radiation (Kα1 of Cu, Co, Mo, Fe or Cr); before, always Cu. The setting is shared with Mineral ID, named in the CSV and saved in sessions.
- Mineral ID results and the mirror plot belong to the spectrum that was searched, with a note when its processing changed since.
- FTIR spectra in transmittance are recognised and converted to absorbance with one click.
- H₂O content: no value for normalized, derivative or transmittance spectra, or when the band is not covered.
- Marked peaks follow the processing; PCA and Monte Carlo results are no longer shown for other data.
- Fit region: decimal commas and high-to-low limits work, text is refused (before, everything was fitted). Map positions off the axis are refused. Resampling never runs past the data.

Reading and saving files:

- UTF-16 and quoted text, Excel data on a later sheet or with uneven columns, trailing separators, column names with spaces; a note when a file holds more sheets or spectra than were opened.
- Ctrl+V loads copied columns as a spectrum. The all-spectra export and map layers open again in Wavenum.
- Sessions keep peak fits; a damaged session file no longer wipes the open spectra; opening a session can be undone.
- Exports write 10 significant digits and name the Wavenum version and source.

Easier to use:

- New shortcuts: Ctrl+S saves the session, Alt+Up/Down selects a spectrum, Alt+Shift+Up/Down moves it, Delete removes it, ? opens the manual.
- Duplicate a spectrum, Alt+click to show only one, Remove all with Undo, Undo for replaced maps and layers.
- Clearer messages throughout, with a green check for success.

## 0.13.4 (2026-12-18)

- Desktop app: "Update" downloads the new installer inside the app and installs it, then restarts Wavenum (the Microsoft Store version still opens the Store).
- Keyboard: Ctrl+Z undoes the last step or brings back a removed spectrum; Ctrl+O opens spectra.
- Mineral ID: "Save .csv" writes the candidate list with scores and references.
- Exported data record the Wavenum version and the processing steps with their settings in two # lines.
- Peak tables: exports and copies carry units (cm⁻¹ or °), the spectrum name, fit profile and R²; Copy says "Copied".
- CSV files open correctly in Excel (cm⁻¹, °, Å and R² no longer garbled).
- Website analytics load only on the Vercel site.

## 0.13.3 (2026-12-18)

- The Windows desktop app is now open source: its Rust core (`wavenum-core/`), Tauri shell and Microsoft Store
  packaging are in this repository under the MIT licence; [DESKTOP.md](DESKTOP.md) explains how to build it.
- Undo after removing a spectrum: a message offers to put it back in its place for 8 seconds.

## 0.13.2 (2026-12-13)
- Autosave: the open spectra (with their processing steps and peaks) are saved on your own computer, never uploaded, and the start screen offers to restore or discard them after a reload, crash or closing the app. Removing every spectrum deletes the saved copy. The privacy page and manual describe it.
- Mineral ID: faster spectral search on the website (about twice as fast, same scores); species names follow IMA style, e.g. Allanite-(Ce); result rows can be chosen with the keyboard.
- Peaks: after a fit, a hint points out a band the residual suggests is missing, with "Add it and refit". Monte Carlo runs that all converge to one value say so instead of drawing an empty histogram.
- Maps: the overview layer is a plain integral, so it is never negative; the map examples show a short tip.
- Easier start: an empty-plot prompt with an "Open a file" button; files can be dropped anywhere in the window, also in the desktop app; the example menu appears at once.
- Website: the app script is about a third of its former size (a smaller Plotly build), example files and scripts are cached, pages always check for updates, and server errors say what to do (offline, file too large, server busy).
- The light or dark theme follows the system until you choose one, and the choice is remembered.

## 0.13.1 (2026-12-10)
- Mineral ID: settings (tolerance, weights, libraries, options) are kept when you switch tools, and a note appears when they change after a search; the results start with a short explanation of the scores and warn when several candidates tie at 100%; the peak tolerance is limited to twice the default (beyond that, wrong phases can outrank the right one); the matching settings come before the library browser.
- Mineral ID: pigments, microplastics, carbohydrates, excipients, drugs, polymers and the archaeological sets are grouped under "Other materials", off by default, and their matches carry a tag (pigment, polymer and so on); once RRUFF is installed the synthetic starter profiles are off by default and tagged "synthetic" when used; the score is described as a match score, not a probability, and a "Close call" note appears when a different phase scores within 2 points of the top match.
- Website: Google Tag Manager / Google Analytics removed, so the site sets no cookies; visits are counted only with cookie-free Vercel Web Analytics. The privacy policy says so, and now states that the desktop app asks GitHub for the latest version number at start-up.
- Manual: source and terms for every downloadable library.
- Mineral ID: Identify is disabled (with a message) when no library is ticked; the close-call note names the rival as a button that shows its mirror plot, with an "Open the plot" link on phones; a note says when no peaks matched, so the scores reflect shape only.
- Number fields pull a value outside their range back into range when you leave them.
- The plot follows its panel's width when panels open or close, and its legend sits above the plot instead of over the peaks.
- Phones: a slimmer header, and taller checkbox rows and input fields. The privacy page links back to the app.
- Number fields can be cleared and retyped without a stuck leading 0.
- Preprocess: the crop step says when its range holds no data and is skipped.
- The Curves menu closes on Escape or a click outside it.
- Tool tabs sit in two rows of three on every screen size; on phones, buttons, menus and section headers are larger to tap.

## 0.13.0 (2026-12-09)
- New look inspired by Apple's design: system blue accents, frosted header and toolbars, segmented controls, round colour wells, Apple-style sliders, menus and focus halo, and an iOS-style tab bar with icons on phones.
- Mineral ID: cosine and Pearson scores stay within range at wide peak tolerances; the tolerance has an upper limit; Identify is blocked (with a message) when every score weight is 0; the score weights sit in a collapsible section below the tolerance; results scroll into view and their details wrap instead of being cut off on phones.
- Easier first use: phones start on the Data panel, examples show a loading label, a "Next: identify the mineral" link and a dot on the Tools tab point to Mineral ID after a spectrum loads, and loading the same file twice numbers the copies.
- Website: warns before a reload or close would discard loaded spectra; the drop zone and the privacy page state that uploaded files are processed in memory and not stored.
- Phones: larger tap targets for the header buttons, checkboxes and tool tabs (two rows of three).

## 0.12.7 (2026-12-03)
- Desktop app: update check in the header. It looks for a newer release at launch and on click, and "Update to vX" opens Wavenum in the Microsoft Store.

## 0.12.6 (2026-11-29)
- Website: descriptive page title, meta description and a main heading for search engines.

## 0.12.5 (2026-11-26)
- Website: "Windows app" button in the header, linking to Wavenum in the Microsoft Store (not shown inside the desktop app).
- Primary buttons use a darker teal, so their white labels meet the WCAG AA contrast ratio (5.5:1, was 3.7:1).

## 0.12.4 (2026-11-26)
- Website: peak fitting and Monte Carlo work on FTIR spectra again (spectra stored from high to low wavenumber were reported as having no peaks in the fit range).
- Desktop app: Monte Carlo and peak fitting use exact derivatives, so Gaussian and Voigt Monte Carlo runs are about 7 times faster.

## 0.12.3 (2026-11-26)
- Monte Carlo deconvolution is 3 to 6 times faster: the runs are fitted directly with SciPy (Levenberg-Marquardt, the method lmfit uses, with exact derivatives), and on the website each request stops at a time budget so long Voigt fits no longer hit the time limit.

## 0.12.2 (2026-11-25)
- Mineral ID keeps its library list when you switch tabs and come back (it showed 0 entries).
- Library browser: a slow reply to an earlier search no longer replaces the results of the current one.
- Monte Carlo deconvolution sends fewer fits per request when many peaks are marked, so runs with 10 peaks finish on the website.
- Header: shorter reference-data summary on mid-width screens, so the theme button no longer wraps in XRD mode.
- New example: carbonaceous matter Raman (D and G bands) to try the carbon geothermometers.
- UCL pigment names lose their trailing semicolons; release binaries no longer contain local build paths.

## 0.12.1 (2026-11-25)
- specDB .mat files are read in the browser on the website (no upload; the hosted site rejected these large files), switch to FTIR and plot the first spectrum at once; the picker offers the rest.

## 0.12.0 (2026-11-25)
- Import specDB MATLAB FTIR databases (.mat v7.3): pick any or all of the stored spectra; spot maps load as their mean.
- Vercel Web Analytics on the website only (the desktop app makes no analytics calls); privacy policy updated.

## 0.11.1 (2026-11-24)
- Desktop app: Google Tag Manager is loaded on the website only, so the desktop app makes no analytics calls.
- Privacy policy states the website's Google Analytics use; Privacy link in the Help window.

## 0.11.0 (2026-11-24)
- Digitizer: axis-calibration labels (Xmin, Xmax, Ymin, Ymax) stay on one line with their icons.
- Phones: the Raman / XRD / FTIR switch gets its own full-width row under the logo, theme and Help buttons, and tool tab
  labels stay on one line.
- Desktop app: the installer now carries every reference library (RRUFF Raman and FTIR, pigments, microplastics,
  polymers, drugs and the others, besides ROD and COD XRD), so nothing has to be downloaded or built after installing.
- Desktop app: exports (figures, CSV, presets, sessions) open a Save As dialog to choose the folder and name, and links (website, release
  notes, manual) open in the system browser. Before, both did nothing.
- Tablets: the header fits on one line (the tagline shows on wide screens only).
- Desktop app packaged for the Microsoft Store; privacy policy page (/privacy.html).

## 0.10.2 (2026-11-23)
- Plot toolbar moved to a vertical column in its own margin, so it no longer overlaps the legend (spectrum, PCA and map
  plots). Exported figures are unchanged.

## 0.10.1 (2026-11-23)
- Interface refresh: white header, segmented technique switch, panels separated by hairline gaps, one corner radius,
  softer buttons and cards, system UI font.
- Accessibility: visible keyboard focus rings, tool tabs announced as tabs, error messages read out by screen readers,
  help window as a proper modal, dark scrollbars and menus in dark mode, reduced motion respected.

## 0.10.0 (2026-11-23)
- Match weights with peaks only now score the peaks of every library entry (before, the candidates were not ranked first, so
  the result was arbitrary).
- Mixture check rewritten: candidate phases come from the sample and from what each of the three best single phases leaves
  unexplained, every pair is scored like a single reference, and a mixture is flagged only when both phases have their own
  peaks in the spectrum. In tests it names both phases more often and flags far fewer pure spectra.
- Community pack: XRD patterns for reidite, hemleyite and elgoresyite, calculated from Crystallography Open Database structures.

## 0.9.1 (2026-11-22)
- CIF files load on the website: the atomic scattering table now ships with the backend.
- Google Search Console verification.

## 0.9.0 (2026-11-22)
- robots.txt and sitemap.xml for search engines.
- CIF files load on the website and without pymatgen: a built-in reader (backend/crystal.py, a port of the
  desktop app's) computes the powder pattern, giving the same peaks as pymatgen.
- Community minerals pack (databases/community): new meteorite shock minerals from published Raman peaks
  (wangdaodeite, akimotoite, hemleyite, majorite, calculated poirierite), the El Ali meteorite phosphates (elaliite,
  elkinstantonite, olsenite) and recent minerals from Eur. J. Mineral. (ellinaite, nannoniite, moabite, silesiaite,
  kenoargentotetrahedrite-(Zn), batoniite, belmonteite) and shock minerals from the type descriptions (tissintite, ahrensite,
  donwilhelmsite, zagamiite, reidite, xieite, liebermannite, lingunite, kopernikite): 24 Raman entries, each with
  its source DOI.
- The community pack also takes XRD entries (d-spacings; kopernikite from its published structure) and FTIR entries.
- Download & build full libraries also fetches the latest community pack; a GitHub workflow checks new entries
  and rebuilds the library.

## 0.8.1 (2026-11-22)
- Monte Carlo fits run in batches of 10 with a progress bar, so the hosted site no longer times out.
- Example maps can be opened from the Data panel's example list; PCA labels keep the end of long names;
  the legend no longer sits under the plot toolbar; pipeline delete buttons use an icon.

## 0.8.0 (2026-11-21)
- Layout for phones and tablets: one panel at a time on phones (Data, Plot, Tools bar), plot beside a side panel on
  tablets; popovers stay on screen; no Plotly toolbar on touch screens.

## 0.7.1 (2026-11-21)
- Include the user manual (frontend/public/manual.html), which 0.7.0 left out of the repository because of
  an over-broad ignore rule.

## 0.7.0 (2026-11-21)
- H₂O quantification from FTIR (Beer–Lambert, after SpecXY/SpecDB) for spectra, fitted peaks and maps, with
  published absorption coefficients for pyroxenes, garnet, olivine and plagioclase and the Libowitzky &
  Rossman (1997) general calibration.
- User manual (20 sections) in the app under Help, saved as PDF from the print dialog; also at /manual.html.
- Version number in the header, linking to the release notes.
- The header shows the reference data searched for the current technique: spectra, distinct phases and libraries.
- Map layers without any values (e.g. a band window outside the axis) are refused with a message.

## 0.6.0 (2026-11-21)
- Monte Carlo peak deconvolution after SpecXY: repeated fits from random starts with a per-peak maximum shift,
  mean ± sd per parameter, histograms and a CSV of all runs.
- CITATION.cff, Zenodo metadata and this changelog.

## 0.5.0 (2026-11-21)
- Map tab: Raman, FTIR, XRD and element maps; intensity, area, ratio, position, FWHM and quality maps;
  calculator, masks, k-means classes, region means and line profiles; Renishaw .wdf maps.
- Figure export as PNG, JPG, TIFF, EPS, SVG or PDF at a chosen DPI; curve selector.
- New despike that keeps narrow real peaks; FTIR starter library; plot refresh and interface fixes.

## 0.4.0 (2026-11-21)
- Vercel deployment with a read-only hosted mode.

## 0.3.1 (2026-11-21)
- Screenshot in the README.

## 0.3.0 (2026-11-21)
- Example files for every supported format, with an Examples menu.

## 0.2.0 (2026-11-21)
- In-app download and build of the reference libraries; fixes to ROD parsing, CIF tags and the XRD wavelength.

## 0.1.1 (2026-11-21)
- Area normalization on NumPy 2; digitizer PDFs rendered with pdf.js.

## 0.1.0 (2026-11-21)
- First public release.
