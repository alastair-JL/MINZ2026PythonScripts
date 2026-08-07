

A small collection of Python Scripts for modelling CAR-T cells.


The central script is the GilesspieModel.py. It does the central thing, and runs a single model.

GilesspieModelPhiTest runs the simulation many many times for multiple Phi values, and allows you to compare them.

Going forward, these two are probably the most useful in terms of proving the concept and clarifying the guts of the model.



AnalyticLethalityCalculator will determine the "expected" number of kills from a single starting cell, given a particular configuration of K,P and Q.

You can compare this over multiple Phi using AnalyticLethalityCalculatorVsPhi

Going forward, these two are probably the most useful for actually understanding the impact of K,P and Q on final outcome.



