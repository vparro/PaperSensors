clear;
clc;
close;

%% Comparação

load('Res3.mat');
e3   = events;
load('Res5y.mat');
y5   = events;
load('Res9a.mat');
att9 = events;
load('Res9y.mat');
y9   = events;
load('ResProvider.mat');




figure
plot(Gr2,e3,'k-',Gr2,y5,'b-.',Gr2,att9,'g:',Gr2,y9,'r--',"linewidth", 2)
grid;
xlabel('Day hour');
ylabel('z-score');
title('Sensors events');
legend('Eye closed - A','Ywan - B','Attention - C','Yawn - C')
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'sensors','eps')


%% Comparando com os acidentes
mdl1 = fitlm(AcidentesFluxoCaminhesUmVeculoCapotamentoETombamentoReta,att9)
figure
plot(Gr2,zscore(AcidentesFluxoCaminhesUmVeculoCapotamentoETombamentoReta),'k--',Gr2,y9,'b-.', "linewidth", 2)
grid;
xlabel('Day hour');
ylabel('z-score');
title('Brazilian Highways risk rate');
legend('Accident Risk','Yawn - C')
set(gca, "linewidth", 2, "fontsize", 17);
saveas(gcf,'Caminhões','eps')
figure
plot(mdl1)
xlabel('Filtered Data');
ylabel('Predicted');
title('Linear model');
legend('Filtered data','Model','Confidence');
set(gca, "linewidth", 1, "fontsize", 17);
saveas(gcf,'ScatterPRF','eps')
