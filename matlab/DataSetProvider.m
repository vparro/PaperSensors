%% Sensor analysis
% Summary
% Data set - accidents
Empresas
Espalhamento
Sensores
Regression
Grouping accidents in two hours
Federal highways
Sensors and the highways
Final analysis


%% Data set - accidents

% 
 \textit{filter}_{k} = \frac{1}{k} \sum_{i=n-k+2}^{n+1} x(h(i)) \\
  

clear;
close all;
load('Provider.mat');
hora = 0: 1 : 23;
clc;

figure
SMK = zscore(movmean(Madeira,3));
[M, Amp, phi] = cosinor(hora,SMK',2*pi/24,0.05);
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'cossinorProvider','eps')

figure
plot(hora,M + Amp*cos(2*pi*hora/24+phi),'k-o', hora,zscore(Madeira),'c-.*',hora,SMK,'b--+');
grid;
xlabel('Day hour');
ylabel('z-score');
title('Accidents - total');
legend('Model', 'Raw','Filtered')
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

%% Empresas


%%%% Movmean filter

CE3 = zscore(movmean(BrutoE3,3)./MotoristasE3);
CE5 = zscore(movmean(BrutoE5,3)./MotoristasE5);
CE9 = zscore(movmean(BrutoE9,3)./MotoristasE9);

%%%% Visualizando
figure
plot(hora,CE3,'-+',hora,CE5,'-*',hora,CE9,'-o',LineWidth=1); legend("A","B","C");grid
title('Accidents normalized and filtered');
xlabel('Day hour');
ylabel('z-score');
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'acidentes','eps')

%%%% Adjustig an harmonic

[M3, Amp3, phi3] = cosinor(hora,CE3',2*pi/24,0.05)
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'cossinor','eps')

figure
[M5, Amp5, phi5] = cosinor(hora,CE5',2*pi/24,0.05)
figure
[M9, Amp9, phi9] = cosinor(hora,CE9',2*pi/24,0.05)
figure
plot(hora,MotoristasE3,hora,MotoristasE5,hora,MotoristasE9)

%% Espalhamento
figure
mdl3 = fitlm(M3 + Amp3*cos(2*pi*hora/24+phi3),CE3);
subplot(1,3,1); plot(mdl3); xlabel('model');ylabel('data'); title('data versus model')
mdl5 = fitlm(M5 + Amp5*cos(2*pi*hora/24+phi5),CE5);
subplot(1,3,2); plot(mdl5); xlabel('model');ylabel('data'); title('data versus model')
subplot(1,3,2)
legend("Position", [0.72811,0.58391,0.23242,0.098958])
mdl9 = fitlm(M9 + Amp9*cos(2*pi*hora/24+phi9),CE9);
subplot(1,3,3); plot(mdl5); xlabel('model');ylabel('data'); title('data versus model')
   

%% Sensores
%%%% Movmean filter

SE3e = zscore(movmean(ME3,3));
SE9a = zscore(movmean(ME9a,3));
SE9b = zscore(movmean(ME9y,3));
SE9e = zscore(movmean(ME9t,3));
SE5b = zscore(movmean(bocejoE5motoristasE5,3));


%%%% Visualizando
figure
plot(hora,SE3e,'k+',hora,SE9a,'bo',hora,SE9b,'-.',hora,SE9e,hora,SE5b,'--',LineWidth=2);grid
figure
[M3e, Amp3e, phi3e] = cosinor(hora,SE3e',2*pi/24,0.05)
figure
[M9e, Amp9e, phi9e] = cosinor(hora,SE9e',2*pi/24,0.05)
figure
[M9b, Amp9b, phi9b] = cosinor(hora,SE9b',2*pi/24,0.05)
figure
[M9a, Amp9a, phi9a] = cosinor(hora,SE9a',2*pi/24,0.05)

%% Regression

mdl3 = fitlm(M3 + Amp3*cos(2*pi*hora/24+phi3),CE3)

mdl5 = fitlm(M5 + Amp5*cos(2*pi*hora/24+phi5),CE5)
mdl3 = fitlm(M9 + Amp9*cos(2*pi*hora/24+phi9),CE9)
mdl3e = fitlm(M3e + Amp3e*cos(2*pi*hora/24+phi3e),SE3e)
mdl9e = fitlm(M9e + Amp9e*cos(2*pi*hora/24+phi9e),SE9e)
mdl9b = fitlm(M9b + Amp9b*cos(2*pi*hora/24+phi9b),SE9b)
mdl9a = fitlm(M9a + Amp9a*cos(2*pi*hora/24+phi9a),SE9a)
mdl9ca = fitlm(M9a + Amp9a*cos(2*pi*hora/24+phi9a),M9 + Amp9*cos(2*pi*hora/24+phi9))
mdl9ca = fitlm(M9b + Amp9b*cos(2*pi*hora/24+phi9b),M9 + Amp9*cos(2*pi*hora/24+phi9))
mdl9ca = fitlm(M9e + Amp9e*cos(2*pi*hora/24+phi9e),M9 + Amp9*cos(2*pi*hora/24+phi9))
mdl9ca = fitlm(M3e + Amp3e*cos(2*pi*hora/24+phi3e),M3 + Amp3*cos(2*pi*hora/24+phi3))

%% Grouping accidents in two hours
figure
plot(sum(reshape(CE3,[2,12])));hold;
plot(sum(reshape(CE5,[2,12])));
plot(sum(reshape(CE9,[2,12])));

%% Federal highways
load('EstradasFederais.mat');

figure
plot(zscore(sum(reshape(accflx(22:45),[2,12]))),LineWidth=3);hold;
plot(sum(reshape(CE3,[2,12])));
plot(sum(reshape(CE5,[2,12])));
plot(sum(reshape(CE9,[2,12])));

mdl = fitlm(zscore(sum(reshape(accflx(22:45),[2,12]))),zscore(sum(reshape(CE3,[2,12]))))
mdl = fitlm(zscore(sum(reshape(accflx(22:45),[2,12]))),sum(reshape(CE5,[2,12])))
mdl = fitlm(zscore(sum(reshape(accflx(22:45),[2,12]))),sum(reshape(CE9,[2,12])))
figure
Accflx = zscore(accflx(23:46));
[Mflx, Ampflx, phiflx] = cosinor(hora,Accflx',2*pi/24,0.05)
mdl9ca = fitlm(Mflx + Ampflx*cos(2*pi*hora/24+phiflx),Accflx')

%% Sensors and the highways

mdl = fitlm(SE3e,Accflx')
mdl = fitlm(SE9a,Accflx')
mdl = fitlm(SE9e,Accflx')
mdl = fitlm(SE9b,Accflx')

%% Final analysis
load('sensores.mat');
mdl = fitlm(zscore(bocejoE5motoristasE5),Accflx')
figure
[ME5, AmpE5, phiE5] = cosinor(hora,zscore(bocejoE5motoristasE5),2*pi/24,0.05)
mdl9ca = fitlm(ME5 + AmpE5*cos(2*pi*hora/24+phiE5),zscore(bocejoE5motoristasE5))
