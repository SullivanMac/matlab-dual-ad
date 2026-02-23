# matlab-dual-ad
Forward mode autodiff class for MATLAB using dual number framework. Calculates derivatives numerically with the accuracy of symbolic diff, without computing or storing symbolic derivative formulas. Can accurately differentiate algorithmically-defined functions which cannot be symbolically differentiated. 

A single evaluation will output the Taylor series of a composition of most built-in functions to desired accuracy. Theory is also developed to support differentiation of functions for which symbolic differentiation fails (e.g. x\to |x|). The theory underpinning this is developed in the included report (theory.pdf). The report is for a different, more limited version of the dual class initially developed as a course project. Some functions mentioned in the report have not yet been implemented into the new version of the class, but the newer version supports higher-order autodiff.

This started as a course project for MAT1850 (graduate applied math) at University of Toronto, but I have been improving it for my research on the Krzyz conjecture and personal interest. 

Files:

readme.txt
theory.pdf
ndual.m
mwe.m 
benchmark.m
