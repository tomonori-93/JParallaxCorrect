# JParallaxCorrect
Fortran library to perform the parallax correction for images captured by geostationary meteorological satellites.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18870145.svg)](https://doi.org/10.5281/zenodo.18870145)

# Features
* Calculation of the parallax based on formulations **without any mathematical approximation**
  * Only geometric approximation: The earth on which original images of satellites are projected is a rotational ellipsoid.
* The core library for [JParallaxCorrect.jl](https://github.com/tomonori-93/JParallaxCorrect.jl) which is a JuliaLang package to easily perform the parallax correction
<!--  * Supporting NetCDF: It is commonly used in meteorological and oceanographical communities. -->

# References
* Tsujino, S., Horinouchi, T., Tsukada, T., Kuo, H.-C., Yamada, H., & Tsuboki, K. (2021). Inner-core wind field in a concentric eyewall replacement of Typhoon Trami (2018): A quantitative analysis based on the Himawari-8 satellite. _Journal of Geophysical Research: Atmospheres_, **126**, e2020JD034434. https://doi.org/10.1029/2020JD034434
  * The original paper using the method.
* Tsujino, S., Tsuboki, K., Kanada, S., Hirano, S., Takahashi, T., Yamaguchi, M., Kato, M., Shimada, U., & Wada, A. (2026): Potential-vorticity bridge and inner-core structural change during mature to weakening phases of Typhoon Neoguri (2025) captured by aircraft and satellite observations. _SOLA_, **22**, 33, [https://doi.org/10.1007/s44393-026-00033-z](https://doi.org/10.1007/s44393-026-00033-z)
  * The forumation was specified in [Supporting Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1007%2Fs44393-026-00033-z/MediaObjects/44393_2026_33_MOESM1_ESM.docx)

<!-- * [Method descriptions](https://tomonori-93.github.io/juparallax/CHECKKK) -->

<!-- * [日本語による手法の定式化とその導出: Formulation and derivation (Japanese document)](https://www.gfd-dennou.org/library/davis/stpk/manual.pdf) -->

<!--# Images
![Test Image 1](image/image1.png) -->



# USAGE
### [Install](install.md)
<!-- ### [How to use and examples](sample/README.md) -->
<!-- ### [Demo](demo/sample.md) -->

# Cite as
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18870145.svg)](https://doi.org/10.5281/zenodo.18870145)

The above DOI corresponds to the latest versioned release as published to Zenodo, where you will find all earlier releases. To cite ro-crate-py independent of version, use https://doi.org/10.5281/zenodo.18870145, which will always redirect to the latest release.

