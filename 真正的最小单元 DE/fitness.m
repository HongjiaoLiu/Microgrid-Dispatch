function [c,result]=fitness(x)
global P_load;
global buy_price;
global sell_price;
%% DE??????
DE_sum=0;
for i=73:95
   DE_temp(i)=abs(x(i+1)-x(i));
   DE_sum=DE_sum+DE_temp(i);
end
f_DE=0;
if(DE_sum<=345)
   f_DE=0;
elseif(DE_sum>345&&DE_sum<=400)
   f_DE=50;
elseif(DE_sum>445&&DE_sum<=500)
   f_DE=500;
else
   f_DE=2000;
end

%% MT??????
MT_sum=0;
for i=97:119
   MT_temp(i)=abs(x(i+1)-x(i));
   MT_sum=MT_sum+MT_temp(i);
end
f_MT=0;
if(MT_sum<=345)
   f_MT=0;
elseif(MT_sum>345&&MT_sum<=400)
   f_MT=200;
elseif(MT_sum>445&&MT_sum<=500)
   f_MT=500;
else
   f_MT=2000;
end
    
%% ??SOC??
SOCMax=150;
SOCMin=5;   
SOC_sum=50;
SOC_sum_delt=0;
n=0.9;
for i=49:72 
    if x(i)>0
       n=-1/0.9; 
    else
        n=0.9; 
    end
      SOC_sum=SOC_sum+n*x(i);
      if  SOC_sum>SOCMax
    SOC_sum_delt= SOC_sum_delt+max(0,SOC_sum-SOCMax); 
      end
      if   SOC_sum<SOCMin
    SOC_sum_delt= SOC_sum_delt+abs(SOC_sum-SOCMin); 
      end
end 
f_SOC=0.05;
if(SOC_sum_delt<=0)
    f_SOC=0;
elseif(SOC_sum_delt>0&&SOC_sum_delt<=10)
   f_SOC=100;
elseif(SOC_sum_delt>10&&SOC_sum_delt<50)
    f_SOC=200;
elseif(SOC_sum_delt>50&&SOC_sum_delt<=100)
    f_SOC=500;
else
    f_SOC=2000;
end

%% ????????? PV+WT+BESS+DE+MT+Grid=Pload
ele_sum=0;
for i=1:24
   ele_temp(i)=abs(x(i)+x(i+24)+x(i+48)+x(i+72)+x(i+96)+x(i+120)-P_load(i));
   ele_sum=ele_sum+ele_temp(i);
end
f_ele=0;
if(ele_sum==0)
   f_ele=0.0;
elseif(ele_sum>0&&ele_sum<=100)
   f_ele=100;
elseif(ele_sum>100&&ele_sum<=500)
   f_ele=500;
elseif(ele_sum>500&&ele_sum<=800)
   f_ele=1000;
else
   f_ele=5000;
end

%% ????????
if ele_sum>4500
    c=1;
else
    c=0;
end
%% ????1?????
%% BESS && DE && MT (???? && ????)
C_DE=0;
C_BESS=0;
C_MT=0;
for i = 1:length(x)
    if i>48&&i<73
      C_BESS=C_BESS+(0.026)*abs(x(i));
    elseif i>72&&i<97
      C_DE=C_DE+(0.128*x(i))+(0.00011*x(i)^2+0.1801*x(i)+6);
    elseif i>96&&i<121
      P_norm = x(i)/65;
      eta_MT = 0.0753*P_norm^3 - 0.3095*P_norm^2 + 0.4174*P_norm + 0.1068;
      C_MT=C_MT+(0.0293*x(i))+2.55/9.8*x(i)/eta_MT;
    end
end
C_OM_F= C_DE+ C_MT+ C_BESS;

%% Grid??
C_grid=0;
for i=121:length(x)
    if x(i)>0
        C_grid=C_grid+buy_price(i-120)*x(i);
    else
        C_grid=C_grid-sell_price(i-120)*x(i);
    end
end

result=C_grid+C_OM_F+f_DE*DE_sum+f_MT*MT_sum+f_SOC*SOC_sum_delt+f_ele*ele_sum;

end
