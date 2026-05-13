close all;
clear ;
clc;
global P_load;
global WT;
global PV;
%%
TestProblem=1;
[lb,ub,dim,fobj] = GetFunInfo(TestProblem);
SearchAgents_no=50; % Number of search agents
Max_iteration=1000; % Maximum number of iterations

[Xbest_DBO,Best_score_DBO,Convergence_curve1]=DBO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[bestFitPSO, bestXPSO, Convergence_curvePSO] = PSO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[fMin_LTWDBO, bestX_LTWDBO, Convergence_curve2] = LTWDBO(SearchAgents_no, Max_iteration,lb,ub,dim,fobj);
[Convergence_curve3]=TDBO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[Convergence_curve4]=WOA(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[bestFitCSA, bestXCSA, Convergence_curve5] = CSA_plot(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
%[bestFitBBO, bestXBBO, Convergence_curve6] = BBO_plot(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[bestFitLS, bestXLS, Convergence_curve7] = LSHADE_SPACMA_plot(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[bestFitCOA, bestXCOA, Convergence_curve8] = LRFDB_COA_plot(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
%[bestFitNGO, bestxNGO, Convergence_curve9] = NGO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj);
[bestFitNSGA2, bestxNSGA2, Convergence_curveNSGA2, PF] = NSGA2(SearchAgents_no, Max_iteration, lb, ub, dim, fobj);

%% Select global best solution across all algorithms
all_scores = [Best_score_DBO, bestFitPSO, fMin_LTWDBO, bestFitCSA, bestFitLS, bestFitCOA, bestFitNSGA2];
all_solutions = {Xbest_DBO, bestXPSO, bestX_LTWDBO, bestXCSA, bestXLS, bestXCOA, bestxNSGA2};
all_names = {'DBO','PSO','LTWDBO','CSA','LSHADE-SPACMA','LRFDB-COA','NSGA2'};
[~, best_idx] = min(all_scores);
pg = all_solutions{best_idx};
Title = sprintf('Minimum Total Cost (%s, %.2f Yuan)', all_names{best_idx}, all_scores(best_idx));

%% Convergence curves
figure(5)
% semilogy(Convergence_curve1,'b-','linewidth',2);
% hold on
% semilogy(Convergence_curve2,'g-','linewidth',2);
% hold on
% semilogy(Convergence_curve3,'m-','linewidth',2);
% hold on
% semilogy(Convergence_curve4,'r-','linewidth',2);
% hold on
% semilogy(Convergence_curve5,'c-','LineWidth',2);
% hold on
% semilogy(Convergence_curve6,'y-','LineWidth',2);
% hold on
% semilogy(Convergence_curve7,'c--','LineWidth',2);
% hold on
% semilogy(Convergence_curve8,'m--','LineWidth',2);
% hold on
% semilogy(Convergence_curve9,'g-.','LineWidth',2);
% hold on
% semilogy(Convergence_curveNSGA2,'g-.','LineWidth',2);
% hold on
figure(5)

semilogy(Convergence_curve1,'-','Color',[1 0.4 0],'LineWidth',2); hold on   % orange
hold on
semilogy(Convergence_curvePSO,'-','Color',[0 0 0],'LineWidth',2); hold on   % black
hold on
semilogy(Convergence_curve2,'-','Color',[0 1 0],'LineWidth',2); hold on     % bright green
hold on
semilogy(Convergence_curve3,'-','Color',[1 0 1],'LineWidth',2); hold on     % magenta
hold on
semilogy(Convergence_curve4,'-','Color',[1 0 0],'LineWidth',2); hold on     % red
hold on
semilogy(Convergence_curve5,'-','Color',[0 1 1],'LineWidth',2); hold on     % cyan
hold on
%semilogy(Convergence_curve6,'-','Color',[1 1 0],'LineWidth',2); hold on     % yellow
%hold on
semilogy(Convergence_curve7,'--','Color',[0.6 0.2 1],'LineWidth',2); hold on % purple
hold on
semilogy(Convergence_curve8,'--','Color',[0 0.8 1],'LineWidth',2); hold on   % sky blue
hold on
%semilogy(Convergence_curve9,'-.','Color',[0 1 0.6],'LineWidth',2); hold on   % green-cyan
%hold on
semilogy(Convergence_curveNSGA2,'-.','Color',[1 0.6 0.2],'LineWidth',2); hold on % light orange
hold on
legend('DBO','PSO','LTWDBO','TDBO','WOA','CSA','LSHADE-SPACMA','LRFDB-COA','NSGA2');
xlabel('Iteration')
ylabel('Operating Cost + Environmental Cost')

%% Print algorithm comparison
comparison = table(all_names', all_scores', 'VariableNames', {'Algorithm','BestScore'});
disp(comparison);

%% Extract best solution (144D: PV1-24, WT25-48, BESS49-72, DE73-96, MT97-120, Grid121-144)
for i=1:24
   pg_PV(i)=pg(i);
end
for i=25:48
    pg_WT(i-24)=pg(i);
end
for i=49:72
    pg_BESS(i-48)=pg(i);
end
for i=73:96
    pg_DE(i-72)=pg(i);
end
for i=97:120
    pg_MT(i-96)=pg(i);
end
for i=121:144
    pg_grid(i-120)=pg(i);
end
%% Plots

figure(4)
subplot(3,1,1)
plot(pg_PV,'m-')
hold on;
plot(PV,'-g*')
xlim([1 24])
legend('Actual PV Power','Predicted PV Power');
xlabel('Time/h')
ylabel('Power/kW')
title('Photovoltaic PV')

subplot(3,1,2)
plot(pg_WT,'m-')
hold on;
plot(WT,'-g*')
xlim([1 24])
legend('Actual Wind Power','Predicted Wind Power');
xlabel('Time/h')
ylabel('Power/kW')
title('Wind Turbine WT')

subplot(3,1,3)
bar(P_load,'facecolor','c')
hold on
plot(P_load,'m-*','linewidth',1.5)
hold on;
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('Microgrid Load Pload')

figure(3)
subplot(3,2,1)
bar(pg_PV)
hold on
plot(pg_PV,'r-*','linewidth',1.5)
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('PV')

subplot(3,2,2)
bar(pg_BESS)
hold on
plot(pg_BESS,'r-*','linewidth',1.5)
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('Battery BESS')

subplot(3,2,3)
bar(pg_DE,'facecolor','g')
hold on
plot(pg_DE,'r-p','linewidth',1.5)
hold on;
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('Diesel Generator DE')

subplot(3,2,4)
bar(pg_MT,'facecolor','m')
hold on
plot(pg_MT,'k-o','linewidth',1.5)
hold on;
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('Micro Turbine MT')

subplot(3,2,5)
bar(pg_grid,'facecolor','b')
hold on
plot(pg_grid,'r-*','linewidth',1.5)
hold on;
xlim([1 24])
xlabel('Time/h')
ylabel('Power/kW')
title('Grid Interaction')

figure(2)
plot(pg_grid,'-ys')
hold on
plot(pg_DE,'-ro')
hold on
plot(pg_PV,'-bs')
hold on
plot(pg_BESS,'-mp');
hold on
plot(pg_MT,'-c>')
xlim([1 24])
legend('Grid','DE','PV','BESS','MT');
xlabel('Time/h')
ylabel('Power/kW')
title(Title)

figure(1)
plot(pg_PV,'-rd')
hold on
plot(pg_WT,'-g*');
hold on
plot(pg_DE,'-ys');
hold on
plot(P_load,'-bo');
xlim([1 24])
legend('PV','WT','DE','Pload');
xlabel('Time/h')
ylabel('Power/kW')
title(Title)
