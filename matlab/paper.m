%% Paper Sensors
% Table of Contents
% Boas práticas
Wood accidents
Accidents per company
Empresa E9
Empresa E9 tired


%% Boas práticas
clear;
close all;
load('Provider.mat');
hora = 0: 1 : 23;
clc;

%% Wood accidents
figure
SMK = zscore(movmean(Madeira,3));
[M, Amp, phi] = cosinor(hora,SMK',2*pi/24,0.05)
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'cossinorProvider','eps')

figure
plot(hora,M + Amp*cos(2*pi*hora/24+phi),'k-',hora,SMK,'b--',"linewidth", 2);
grid;
xlabel('Day hour');
ylabel('z-score');
title('Accidents - total');
legend('Model','Filtered')
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'totalProvider','eps')

mdlProvider = fitlm(M + Amp*cos(2*pi*hora/24+phi),SMK);
plot(mdlProvider);
xlabel('Filtered Data');
ylabel('Predicted');
title('Linear model');
legend('Filtered data','Model','Confidence');

set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'ScatterProvider','eps')
mdlProvider

%% Accidents per company
close all;
figure
SB3 = zscore(movmean(ME3,3));
plot(hora,SB3,hora,zscore(ME3));
figure
[M3, Amp3, phi3] = cosinor(hora,SB3',2*pi/24,0.05)
mdlE3 = fitlm(M3 + Amp3*cos(2*pi*hora/24+phi3),SB3)
figure
plot(mdlE3)

%% Empresa E9

SE9a = zscore(movmean(ME9a,3));
plot(hora,SE9a,hora,zscore(ME9a));
figure
[M9a, Amp9a, phi9a] = cosinor(hora,SE9a',2*pi/24,0.05)
mdlE9a = fitlm(M9a + Amp9a*cos(2*pi*hora/24+phi9a),SE9a)
figure
plot(mdlE9a)

%% Empresa E9 tired
SE9t = zscore(movmean(ME9t,3));
plot(hora,SE9t,hora,zscore(ME9t));
figure
[M9t, Amp9t, phi9t] = cosinor(hora,SE9t',2*pi/24,0.05)
mdlE9t = fitlm(M9t + Amp9t*cos(2*pi*hora/24+phi9t),SE9t)
figure
plot(mdlE9t)
