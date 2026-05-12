%% 淘个代码 %%
% 2023/07/31 %
%微信公众号搜索：淘个代码
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [fMin , bestX, Convergence_curve ] = LTWDBO(pop, M,c,d,dim,fobj  )

P_percent = 0.3;    % The population size of producers accounts for "P_percent" percent of the total population size


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
pNum = round( pop *  P_percent );    % The population size of the producers


lb= c.*ones( 1,dim );    % Lower limit/bounds/     a vector
ub= d.*ones( 1,dim );    % Upper limit/bounds/     a vector
%Initialization
for i = 1 : pop
% 10种 混沌映射类型选择，1-10分别为，tent、Logistic、Cubic、chebyshev、Piecewise、sinusoidal、Sine,ICMIC, Circle,Bernoulli
    x( i, : ) = lb + (ub - lb) .* chaos( 3,1, dim );
    fit( i ) = fobj( x( i, : ) ) ;
end

pFit = fit;
pX = x;
XX=pX;
[ fMin, bestI ] = min( fit );      % fMin denotes the global optimum fitness value
bestX = x( bestI, : );             % bestX denotes the global optimum position corresponding to fMin

% Start updating the solutions.
for t = 1 : M

    [fmax,B]=max(fit);
    worse= x(B,:);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
   

    for i = 1 : pNum
    
        if(rand<0.5)
            
            a=rand(1,1);
            if (a>0.1)
                a=1;
            else
                a=-1;
            end
            x( i , : ) = pX(  i , :)+0.3*abs(pX(i , : )-worse)+a*0.1*(XX( i , :)); % Equation (1)
        else
            aaa= randperm(180,1);
            if ( aaa==0 ||aaa==90 ||aaa==180 )
                x(  i , : ) = pX(  i , :);
            end
            theta= aaa*pi/180;
            x(  i , : ) = pX(i,:)+tan(theta).*abs(pX(i , : )-XX( i , :));    % Equation (2)
        end

        x(i,:) = Bounds(x(i,:),lb,ub);
        fit(i) = fobj(x(i,:));
    end
    [ fMMin, bestII ] = min( fit );      % fMin denotes the current optimum fitness value
    bestXX = x( bestII, : );             % bestXX denotes the current optimum position

    R=1-t/M;                           %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Xnew1 = bestXX.*(1-R);
    Xnew2 = bestXX.*(1+R);                    %%% Equation (3)
    Xnew1= Bounds( Xnew1, lb, ub );
    Xnew2 = Bounds( Xnew2, lb, ub );
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Xnew11 = bestX.*(1-R);
    Xnew22 =bestX.*(1+R);                     %%% Equation (5)
    Xnew11= Bounds( Xnew11, lb, ub );
    Xnew22 = Bounds( Xnew22, lb, ub );
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    rg=2-((2)*t/M); 
    for i = ( pNum + 1 ) :round( pop * 0.5)                   % Equation (4)
        x( i, : )=bestXX+((rand(1,dim)).*(pX(i,:)-Xnew1)+(rand(1,dim)).*(pX(i,:)-Xnew2));
        r=rand*rg;
        L = bestXX-pX(i,:);
        LP = L.*rand(1,dim);
        alph = L.*L+LP.*LP-2*LP.*L.*cos(2*pi*rand(1,dim));
        x(i,:)  = bestXX+r*alph;%(rand-1)
        x(i, : ) = Bounds( x(i, : ), Xnew1, Xnew2 );
        fit(i ) = fobj(  x(i,:) ) ;
    end
    for i = round( pop * 0.45)+1: round( pop * 0.65)                  % Equation (6)
        x( i, : )=pX( i , : )+((randn(1)).*(pX( i , : )-Xnew11)+((rand(1,dim)).*(pX( i , : )-Xnew22)));
        x(i, : ) = Bounds( x(i, : ),lb, ub);
        fit(i ) = fobj(  x(i,:) ) ;
    end
    
    for j = round( pop * 0.65)+1 : pop                 % Equation (7)
        x( j,: )=bestX+randn(1,dim).*((abs(( pX(j,:  )-bestXX)))+(abs(( pX(j,:  )-bestX))))./2;
        x(j, : ) = Bounds( x(j, : ), lb, ub );
        fit(j ) = fobj(  x(j,:) ) ;
        
    end
    % Update the individual's best fitness vlaue and the global best fitness value
    XX=pX;
    
%% 莱维飞行
        [~, sortOrder1]=sort(fit);
        kk2=x(sortOrder1,:);
        xbest = kk2(1,:);  %全局最佳粒子对应的位置
        RL = 0.005*levy(pop,dim,1.2);
        % Levy Flight Walk Strategy
         for i = 1 : pop  
                L = xbest-x(i,:);
                Hx(i, : )  = xbest+L.*RL(i,:);
                Hx(i, : ) = Bounds( Hx(i, : ), lb, ub );
                Hfit(i ) = fobj( Hx(i,:) );
         end

    %贪婪策略
      for i = 1 : pop
            if ( Hfit( i ) < pFit( i ) )
                pFit( i ) = Hfit( i );
                pX( i, : ) = Hx( i, : );
            end
      end

    for i = 1 : pop
        if ( fit( i ) < pFit( i ) )
            pFit( i ) = fit( i );
            pX( i, : ) = x( i, : );
        end
        if( pFit( i ) < fMin )
            % fMin= pFit( i );
            fMin= pFit( i );
            bestX = pX( i, : );
            %  a(i)=fMin;
        end
    end

    Convergence_curve(t)=fMin;

end

% Application of simple limits/bounds
function s = Bounds( s, Lb, Ub)
% Apply the lower bound vector
temp = s;
I = temp < Lb;
temp(I) = Lb(I);

% Apply the upper bound vector
J = temp > Ub;
temp(J) = Ub(J);
% Update this new move
s = temp;
