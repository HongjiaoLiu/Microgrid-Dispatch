function obj = prob(x)

[c,y(1)] = fitness(x);
%% ????2:??????
% ???2: ????(?/kg), ????(g/kW·h), ?/1000??g->kg
% DE: CO2=680, SO2=0.306, NOx=10.09
% MT: CO2=724, SO2=0.0036, NOx=0.2
% Grid: CO2=889, SO2=1.8, NOx=1.6
C_DE_en=0;
C_grid_en=0;
C_MT_en=0;
for i=1:144
    if i>72&&i<97
      C_DE_en=C_DE_en+(0.023*680+6*0.306+8*10.09)/1000*x(i); 
    elseif i>96&&i<121
      C_MT_en=C_MT_en+(0.023*724+6*0.0036+8*0.2)/1000*x(i);
    end  
end
for i=121:144
    if x(i)>0
        C_grid_en=C_grid_en+(0.023*889+6*1.8+8*1.6)/1000*x(i);
    else
        C_grid_en=C_grid_en+0;
    end
end
C_en= C_DE_en+ C_MT_en+ C_grid_en;
y(2) =C_en;

obj=y(1)+y(2);
end
