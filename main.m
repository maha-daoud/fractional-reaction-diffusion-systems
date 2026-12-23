% Run this script from the repository directory.
clear; clc;
cfg = parameters('polynomial');
% Other examples: 'exponential', 'linear', 'custom'.
% Edit parameters.m or override any cfg field here.
solution = solve_system(cfg);
plot_results(solution,cfg);
