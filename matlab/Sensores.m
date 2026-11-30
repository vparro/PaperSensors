%% Análise de dados da Provider
clear;
clc;
close all;

load('EstradasFederais.mat')

horas = 0: 1 : 23;
acc   = acc(23:46);
flx   = flx(23:46);


%%%% Aplicando média móvel nos acidentes

MMaccflx = movmean(acc./flx,3);


%% Analise das estradas federais



figure
plot(horas,zscore(acc./flx),horas,zscore(MMaccflx),LineWidth=3);
grid minor;
legend('Risk','Z-score')

figure

[M, Amp, phi] = cosinor(horas,MMaccflx',2*pi/24,0.05)

mdl = fitlm(M + Amp*cos(2*pi*horas/24+phi),MMaccflx)

%% Análise dos sensores
close all;
load('sensores.mat')
figure
SB3 = movmean(bocejoE3./motoristasE3,3);
plot(hora,SB3,hora,bocejoE3./motoristasE3);
figure
[M, Amp, phi] = cosinor(hora,SB3,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SB3)

%% Bocejo E9
figure
SB9 = movmean(bocejoE9./motoristasE9,3);
plot(hora,SB9,hora,bocejoE9./motoristasE9);
figure
[M, Amp, phi] = cosinor(hora,SB9,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SB9)


%% Fadiga E3
figure
SF3 = movmean(fadigaE3./motoristasE3,3);
plot(hora,SF3,hora,fadigaE3./motoristasE3);
figure
[M, Amp, phi] = cosinor(hora,SF3,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SF3)


%% Fadiga E9
figure
SF9 = movmean(fadigaE9./motoristasE9,3);
plot(hora,SF9,hora,fadigaE9./motoristasE9);
[M, Amp, phi] = cosinor(hora,SF9,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SF9)


%% Atencao E9
figure
SA9 = movmean(aviso_atencaoE9./motoristasE9,3);
plot(hora,SA9,hora,aviso_atencaoE9./motoristasE9);
[M, Amp, phi] = cosinor(hora,SA9,2*pi/24,0.05)
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SA9)

%% Análise de todos os acidentes
figure
load('Provider.mat');
SMK = movmean(Madeira,3);
plot(hora,Madeira,hora,SMK);
[M, Amp, phi] = cosinor(hora,SMK,2*pi/24,0.05);
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),SMK)

%% Análise com os acidentes das estradas federais
close all;
mdl = fitlm(MMaccflx,SB9)
plot(hora,zscore(accflx(24:47)),hora,zscore(SMK'));
xticks(0:1:23);
grid

%% Acidentes Provider E3
figure
AC3  = movmean(acidentesE3./motoristasE3,3);
[M, Amp, phi] = cosinor(hora,AC3,2*pi/24,0.05);
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),AC3)

%% Acidentes Provider E5
figure
AC5  = movmean(acidentesE5./motoristasE5,3);
[M, Amp, phi] = cosinor(hora,AC5,2*pi/24,0.05);
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),AC5)


%% Acidentes Provider E9

figure
AC9  = movmean(acidentesE9./motoristasE9,3);
[M, Amp, phi] = cosinor(hora,AC9,2*pi/24,0.05);
mdl = fitlm(M + Amp*cos(2*pi*hora/24+phi),AC9)

%% Acidentes e sensores
figure
mdl = fitlm(MMaccflx,AC3)
figure
plot(hora,zscore(MMaccflx),hora,zscore(SB3))

%% Analisando com dados agrupados de 3 em 3 horas

AC3b        = zscore(sum(reshape(AC3,[3,8])));
AC5b        = zscore(sum(reshape(AC5,[3,8])));
AC9b        = zscore(sum(reshape(AC9,[3,8])));
MMaccflxn   = zscore(sum(reshape(MMaccflx,[3,8])));
SB3b        = zscore(sum(reshape(SB3,[3,8])));
SA9b        = zscore(sum(reshape(SA9,[3,8])));
SB9b        = zscore(sum(reshape(SB9,[3,8])));

horab = 0:3:21;

figure
plot(horab, AC3b,horab, AC5b,horab, AC9b,horab,MMaccflxn,LineWidth=3)
mdl = fitlm(MMaccflxn,SA9b)
figure
plot(horab, SB3b,horab, SA9b,horab, SB9b,horab,MMaccflxn,LineWidth=3)
