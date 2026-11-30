close all;
clear;
clc;


%% Data analysis
%%%%% Reading the dataste of E3 events
ReadE3_2018_2019;

%%%%% Number of events
size(HORA)
%%%%% Number of ocurrencies
[Gc1,Gr1] = groupcounts(HORA);
load('ResE3e.mat')
%%%%% Visualizing the Ocurrencies

figure
plot(zscore(movmean(Gc1,3)));
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'E3','eps')
clearvars -except Gc1 Gr1

%%%%% Reading the dataste of E3 events
ReadE3_2019_2019;

%%%%% Number of events
size(HORA)
%%%%% Number of ocurrencies
[Gc2,Gr2] = groupcounts(HORA);

%%%%% Visualizing the Ocurrencies

figure
plot(Gr2,zscore(movmean(Gc2,3)));
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'E3','eps')

%% Final analysis
%%%%% Visualizing the Ocurrencies

events = zscore(movmean(Gc2+Gc1,3));
figure
plot(Gr2,events);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'E3','eps')
load('Provider.mat')

figure
plot(Gr2,MotoristasE3);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
%%%%% Filtering and normalizing

aux    = movmean([(Gc2+Gc1)' (Gc2+Gc1)' (Gc2+Gc1)'],3)

events = zscore(aux(25:48)'./MotoristasE3);

figure
plot(Gr2,events);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
%%%%% Harmonic model

figure
[M, Amp, phi] = cosinor(Gr2,events,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*Gr2/24+phi),events')
figure
plot(mdl)

%% accidents
CE3 = zscore(movmean(BrutoE3,3)./MotoristasE3);

figure
plot(Gr2,CE3);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Company A');
legend('Model')
mdl = fitlm(events',CE3)
figure
plot(mdl)
xlabel('Filtered Data');
ylabel('Predicted');
title('Linear model');
legend('Filtered data','Model','Confidence');
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'ScatterE3','eps')
