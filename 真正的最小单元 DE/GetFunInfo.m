function [lb,ub,dim,fobj]  = GetFunInfo(TestProblem)
switch TestProblem
    case 1
        global P_load;
        global WT;
        global PV;
        global buy_price;
        global sell_price;
        data=xlsread('data.xlsx');
        P_load=data(:,1);
        PV=data(:,2);
        WT=data(:,3);
        buy_price=data(:,4);
        sell_price=data(:,5);
        BESSMax_dischar=30;
        BESSMax_char=-30;
        DEMax=30;
        DEMin=6;
        MTMax=30;
        MTMin=3;
        GridMax=30;
        GridMin=-30;
        for n=1:144 %6*24=144 (PV,WT,BESS,DE,MT,Grid)
            if n<25
                lower_bound(n)=0;
                upper_bound(n) =PV(n);
            end
            if n>24&&n<49
                lower_bound(n)=0;
                upper_bound(n) =WT(n-24);
            end
            if n>48&&n<73
                lower_bound(n)=BESSMax_char;
                upper_bound(n) =BESSMax_dischar;
            end
            if n>72&&n<97
                lower_bound(n)=DEMin;
                upper_bound(n) =DEMax;
            end
            if n>96&&n<121
                lower_bound(n)=MTMin;
                upper_bound(n) =MTMax;
            end
            if n>120&&n<145
                lower_bound(n)=GridMin;
                upper_bound(n) =GridMax;
            end
        end
        fobj = @Fun;
        dim = 144;
        lb = lower_bound;
        ub = upper_bound;      
end

function o=Fun(x)
o=prob(x);
end
end
