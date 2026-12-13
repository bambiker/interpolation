# CUTHI
“Clusters Unifying Through Hiding” Interpolation  (CUTHI)

An addition to IDW interpolation that improves accuracy and eliminates the bull's-eye effect.

Need interpolation for your research/project? You can freely use the code here. If you need assistance, you can email me: nir.benmoshe@mail.huji.ac.il

You can easily add additional weights to the interpolation, for example, land use. If you can't do it on your own, you can add an issue, and I will add this option.

*Don't forget to cite :*\
Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030

**An update**: Sensitivity tests indicate that adjusting the IDW weight power to zero (alpha=0) will improve the accuracy of CUTHI. More graphs to support this will be posted later.

**An update** One may calculate the power of s outside the multiplication, the calculation will be faster (Adi ross) 

# Download IDW and CUTHI
* Python: Look at the [cuthi.ipynb](cuthi.ipynb) to copy the function code and the example code.
* C: Look at the [cuthi.c](cuthi.c) to copy the function code and the example code.
* Java: Look at the [cuthi.java](cuthi.java) to copy the function code and the example code.

# Compare
CUTHI's accuracy is higher when there are a large number of stations (over twenty) thanks to the new weight that handles inhomogeneous spatial distribution of stations. This method also handles the bull's-eye effect created in IDW.

<img src="cuthimapidw.png" width="40%"><img src="cuthimapcuthi.png" width="40%">

CUTHI and IDW accuracy (coefficient of determination) as a function of amount of stations
<img src="cuthi-r2-rain.png">

