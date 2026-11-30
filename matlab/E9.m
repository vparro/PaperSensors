close all;
clear;
clc;


%% data set
%%%%%  Reading the data

ReadE9y;

%%%%% Categories

Categories = unique(Tipo1)
%%%%% Filtering the types 

Cat1      = hour(DataDaOcorrncia1(Tipo1 == Categories(1))); 
Cat2      = hour(DataDaOcorrncia1(Tipo1 == Categories(2)));

%%%%% Number of ocurrencies
[Gc1,Gr1] = groupcounts(Cat2);

figure
plot(Gr1,zscore(movmean(Gc1,3)));
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company B - Yawn');
legend('Model')
load('Provider.mat')

figure
plot(Gr1,MotoristasE9);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')

%% Analysis
%%%%% Filtering and normalizing

events = zscore(movmean(Gc1,3)./MotoristasE9);

figure
plot(Gr1,events);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')

%%%%% Harmonic model

figure
[M, Amp, phi] = cosinor(Gr1,events,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*Gr1/24+phi),events')
figure
plot(mdl)

%% accidents
CE9 = zscore(movmean(BrutoE9,3)./MotoristasE9);

figure
plot(Gr1,CE9);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
mdl = fitlm(events',CE9)
figure
plot(mdl)
xlabel('Filtered Data');
ylabel('Predicted');
title('Linear model');
legend('Filtered data','Model','Confidence');
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'ScatterE5','eps')

