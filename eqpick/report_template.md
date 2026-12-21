---
title: "Location of the {date} earthquake with HYPO71"
author: "[AUTHOR: your name]"
---

## 1. Introduction

This report determines the origin time, epicentre, focal depth and magnitude of an earthquake on {date} (UTC). P and S arrival times were picked on three-component seismograms and inverted with HYPO71 (Lee and Lahr, 1975).<!--ref--> The result is compared with published solutions.<!--/ref-->

## 2. Data

- **Waveforms:** three-component SAC files from {n_folder} stations. **[AUTHOR: name the network and the data centre.]**
- **Station coordinates and velocity model:** `model.inp`, a 1-D P-wave model with {n_layers} layers. **[AUTHOR: name the source of the model.]**
<!--ref-->
- **Published solution:** {ref_name}, read from {ref_url} on {ref_date}.
<!--/ref-->

P was picked at {n_picked} of the {n_folder} stations (Figure 1). Not picked: {pending}.

![Figure 1. Stations, HYPO71 epicentre (red star) and published epicentres. Filled triangles are the stations whose P arrival has weight in the solution.](fig1_station_map.png){{width=4.6in}}

## 3. Method

1. **Picking.** The first P and S arrivals were picked on the three-component records by hand. Each P and S pick has an onset (I impulsive, E emergent), a first motion (U up, D down, blank if unclear) and a weight from 0 (full weight) to 4 (not used). HYPO71 uses the times and weights; the motions do not change the location. The end of the coda (F) was picked for the magnitude.
2. **Location.** HYPO71 uses Geiger's method: starting from a trial hypocentre, it adjusts origin time, latitude, longitude and depth by least squares until the travel-time residuals are smallest. The trial depth was {ztr:g} km and Vp/Vs was {pos:g}. The distance weight is 1 up to {xnear:g} km and falls to 0 at {xfar:g} km, so more distant stations do not affect the hypocentre. The program was HYPO71PC in the version of Earthworm, with its correction for station elevation switched off.
3. **Duration magnitude (MD).** For each station, MD = -0.87 + 2.00 log10(F - P) + 0.0035 D, where F - P is in seconds and D is the epicentral distance in km (Lee et al., 1972). The event MD is the mean over the stations, as computed by HYPO71. MD was converted to ML with relations published for Taiwan.
4. **Local magnitude (ML).** ML was also measured directly from the waveforms. The SAC files hold ground velocity in m/s (instrument response already removed). Each horizontal record was turned into a Wood-Anderson record (period 0.8 s, damping 0.8, magnification 2800), and ML = log10 A - log10 A0, with A the peak amplitude in mm. For a shallow earthquake (depth up to 35 km), with epicentral distance D and hypocentral distance R in km, log10 A0 = -0.00716 R - log10 R - 0.39 for D up to 80 km, and -0.00261 R - 0.83 log10 R - 1.07 beyond (Shin, 1993). A is the vector sum of the two horizontal peaks, the practice of the Central Weather Administration of Taiwan. The functions of Guan et al. (2020), with the mean of the two peaks, were applied for comparison. Sensors with a dead horizontal component, or with ML more than 1 unit from the median, were left out.

<!--auto-->
5. **Automatic picking.** The same records were picked by six automatic methods, and the result was compared with the manual picks. Four are conventional: STA/LTA (Allen, 1978), STA/LTA followed by the Akaike information criterion (Maeda, 1985), kurtosis (after Saragiotis et al., 2002) and the AR-AIC picker of ObsPy (Beyreuther et al., 2010). Two are neural networks run through SeisBench (Woollam et al., 2022) with their original weights: PhaseNet (Zhu and Beroza, 2019) and EQTransformer (Mousavi et al., 2020).
6. **Association.** An automatic picker also triggers on noise and later phases. For every node of a grid over the network, each pick gives an origin time; the node where most picks agree within 2.5 s gives the event, and only those picks are kept. The idea follows REAL (Zhang et al., 2019).
7. **Second location method.** As an independent check, the hypocentre was also found by a global grid search with the equal-differential-time (EDT) likelihood, the method used by NonLinLoc (Lomax et al., 2000). The code is our own, not the NonLinLoc program. It uses the same velocity model, Vp/Vs and {xfar:g} km distance limit as HYPO71, and assumes a travel-time error of 5 %.
<!--/auto-->

![Figure 2. Vertical-component record section, band-pass filtered 1-10 Hz for display, each trace normalised. Green: P picks. Red: S picks.](fig2_record_section.png){{width=5.6in}}

![Figure 3. Unfiltered vertical and horizontal seismograms of the nearest stations with both picks.](fig3_near_station_picks.png){{width=5.6in}}

## 4. Results

**Table 1. Hypocentre from this study<!--ref--> and from published catalogues<!--/ref-->.**

{table_result}

The epicentre is {lat}°N, {lon}°E ({lat_text} N, {lon_text} E) at a depth of {depth} km, with origin time {time} UTC. The solution uses {n} readings ({nP} P and {nS} S). The azimuthal gap is {gap}° and the nearest station is {dmin} km away. The RMS residual is {rms} s, the standard errors are {erh} km horizontally and {erz} km vertically, and the HYPO71 quality is {q}.<!--md--> The duration magnitude is MD {md}.<!--/md--><!--ml--> The local magnitude from the amplitudes is ML {ml} ± {ml_sd} ({ml_n} sensors).<!--/ml-->

**Table 2. Stations with P weight in the solution. All {n_picked} stations are in `stations.csv`.**

{table_used}

![Figure 4. Travel-time residuals against distance. Open symbols have zero weight.](fig4_residuals.png){{width=5.6in}}

<!--auto-->
**Table 3. Automatic minus manual pick times at stations that have both. Auto: stations picked by the method. Both: stations also picked by hand. Last column: share within 0.5 s of the manual pick.**

{table_auto}

![Figure 5. Automatic minus manual pick times. Each tick is one station, the circle is the median, and the grey band is ±0.5 s. Differences beyond 4 s are drawn at the edge.](fig5_auto_vs_manual.png){{width=5.6in}}

**Table 4. Location from every set of picks, by HYPO71 and by the grid search (EDT). ±: standard error of the depth. ML: from the amplitudes, Shin (1993).<!--ref--> Offset: distance to the epicentre of {ref_name}.<!--/ref-->**

{table_solutions}
<!--/auto-->

## 5. Discussion

**Location.** {compare} The formal errors describe only the scatter of the residuals under the assumed model. They do not include errors in the velocity model itself, so they should not be read as the total uncertainty.

**Depth.** Depth trades off with origin time and is best controlled by stations closer than about one focal depth. The nearest station is at {dmin} km and the focus is at {depth} km.

**Residuals.** Stations used in the solution with a P or S residual above 1 s: {big}. Such residuals can come from a mispicked phase or from real velocity differences that a 1-D model cannot represent. The {n_far} stations with zero weight have a mean P residual of {far_mean} s. A positive value means arrivals later than predicted, as expected when a weak refracted first arrival is missed or when the real velocity is lower than in the model. **[AUTHOR: state what you saw when you re-checked these stations.]**

<!--auto-->
**Automatic and manual picks.** {best} The manual picks are not error-free, so a difference in Table 3 is not always an error of the automatic method. S is harder than P for the conventional methods because it arrives inside the P coda, and they tend to pick it late. **[AUTHOR: open two or three stations with large differences and say which pick is right.]**

**Location methods.** Table 4 separates two effects: the picks (same locator, different rows) and the locator (same picks, HYPO71 against grid search). The grid search accounts for an error of the velocity model and weights down picks that disagree with the others, so one bad pick has less influence than in least squares. Its depth depends on the assumed model error, so it should be read together with its standard error.
<!--/auto-->

**Magnitude.** <!--md-->Station MD values range from {md_min} to {md_max} (n = {n_md}). Stations more than 0.5 below the event mean: {low}. {shared_note} MD cannot exceed the length of the records: with F at the last sample of every record, the mean MD would be {md_cap}. The formula itself was calibrated on small earthquakes in California.<!--/md--><!--ml--> The amplitudes give ML {ml} ± {ml_sd}. The mean is {ml_near} within 80 km and {ml_far} beyond, and a large difference means that the attenuation function does not fit this region.<!--/ml-->

**Table 5. ML converted from MD with relations published for Taiwan, and ML measured from the amplitudes.**

{table_ml}

## 6. Conclusion

The {date} earthquake was located at {lat}°N, {lon}°E, depth {depth} km, origin time {time} UTC<!--ml-->, with ML {ml}<!--/ml-->. The location quality is {q} (RMS {rms} s, gap {gap}°). **[AUTHOR: add your own conclusion.]**

## References

- Guan, Z.-K., Kuo-Chen, H., and Sun, W.-F. (2020). Re-calculation of the attenuation functions for Local Magnitude from the upgraded Central Weather Bureau Seismic Network in Taiwan. *Terrestrial, Atmospheric and Oceanic Sciences*, 31(4), 479-486. https://doi.org/10.3319/TAO.2020.06.16.01
- Lee, W. H. K., Bennett, R. E., and Meagher, K. L. (1972). *A method of estimating magnitude of local earthquakes from signal duration*. U.S. Geological Survey Open-File Report 72-223.
- Lee, W. H. K., and Lahr, J. C. (1975). *HYPO71 (Revised): a computer program for determining hypocenter, magnitude, and first motion pattern of local earthquakes*. U.S. Geological Survey Open-File Report 75-311.
- Natural Earth. 1:10m coastline (Figure 1). https://www.naturalearthdata.com
- Shin, T.-C. (1993). The calculation of local magnitude from the simulated Wood-Anderson seismograms of the short-period seismograms in the Taiwan area. *Terrestrial, Atmospheric and Oceanic Sciences*, 4(2), 155-170. https://doi.org/10.3319/TAO.1993.4.2.155(T)
<!--auto-->
- Allen, R. V. (1978). Automatic earthquake recognition and timing from single traces. *Bulletin of the Seismological Society of America*, 68(5), 1521-1532. https://doi.org/10.1785/BSSA0680051521
- Beyreuther, M., et al. (2010). ObsPy: a Python toolbox for seismology. *Seismological Research Letters*, 81(3), 530-533. https://doi.org/10.1785/gssrl.81.3.530
- Lomax, A., Virieux, J., Volant, P., and Berge-Thierry, C. (2000). Probabilistic earthquake location in 3D and layered models. In *Advances in Seismic Event Location*, 101-134. https://doi.org/10.1007/978-94-015-9536-0_5
- Maeda, N. (1985). A method for reading and checking phase time in auto-processing system of seismic wave data. *Zisin*, 38(3), 365-379. https://doi.org/10.4294/zisin1948.38.3_365
- Mousavi, S. M., Ellsworth, W. L., Zhu, W., Chuang, L. Y., and Beroza, G. C. (2020). Earthquake transformer: an attentive deep-learning model for simultaneous earthquake detection and phase picking. *Nature Communications*, 11, 3952. https://doi.org/10.1038/s41467-020-17591-w
- Saragiotis, C. D., Hadjileontiadis, L. J., and Panas, S. M. (2002). PAI-S/K: a robust automatic seismic P phase arrival identification scheme. *IEEE Transactions on Geoscience and Remote Sensing*, 40(6), 1395-1404. https://doi.org/10.1109/TGRS.2002.800438
- Woollam, J., et al. (2022). SeisBench: a toolbox for machine learning in seismology. *Seismological Research Letters*, 93(3), 1695-1709. https://doi.org/10.1785/0220210324
- Zhang, M., Ellsworth, W. L., and Beroza, G. C. (2019). Rapid earthquake association and location. *Seismological Research Letters*, 90(6), 2276-2284. https://doi.org/10.1785/0220190052
- Zhu, W., and Beroza, G. C. (2019). PhaseNet: a deep-neural-network-based seismic arrival-time picking method. *Geophysical Journal International*, 216(1), 261-273. https://doi.org/10.1093/gji/ggy423
<!--/auto-->
