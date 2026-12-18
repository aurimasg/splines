# Splines
A collection of interpolating splines.
# Intro
Related article is at https://gasiulis.name/new-spline/

Try splines implemented here at https://gasiulis.name/interpolating-splines/

This repository contains a few interpolating splines, including S9, my own G²-continuous, low curvature variation spline. Each solver has cyclic and acyclic variants and produces either cubic or quadratic Bézier curves. Implemented splines are these -
* [CubicC2](Splines/SplineCubicC2.h). C²-continuous cubic spline.
* [CubicG2](Splines/SplineCubicG2.h). G²-continuous cubic spline based on [this paper](https://spline.technology/paper1.pdf).
* [Hobby spline](Splines/SplineHobby.h).
* [Adobe κ-Curves](Splines/SplineKappa.h). G²-continuous spline allegedly used in Adobe Illustrator as claimed by [the paper](https://zhipeiyan.github.io/projects/kCurves/kCurves.pdf). In reality Illustrator implements either heavily modified or a different spline.
* [S9](Splines/SplineS9.h). G²-continuous spline based on non-polynomial curves with low curvature variation.
* [QuarticC3](Splines/SplineQuarticC3.h). C³-continuous quartic spline.
* [QuinticC4](Splines/SplineQuinticC4.h). C⁴-continuous quintic spline.

