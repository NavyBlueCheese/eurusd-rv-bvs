clc
clear
close all

if ~isfolder(fullfile(pwd, 'results'))
    mkdir('results')
end
if ~isfolder(fullfile(pwd, 'figures'))
    mkdir('figures')
end
diary(fullfile('results', 'log.txt'))

Build_Data
Tuning
Full_Sample
Out_of_Sample
Evaluation
Make_Figures

diary off
