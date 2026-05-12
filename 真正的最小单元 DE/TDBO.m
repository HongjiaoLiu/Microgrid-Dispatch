function [ Convergence_curve ] = TDBO(N, Max_iteration,lb,ub,dim,fobj  )
   P_percent = 0.2;    % The population size of producers accounts for "P_percent" percent of the total population size       
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
pNum = round( N *  P_percent );    % The population size of the producers   


lb= lb.*ones( 1,dim );    % Lower limit/bounds/     a vector
ub= ub.*ones( 1,dim );    % Upper limit/bounds/     a vector

%Initialization
for i = 1 : N
    
  x( i, : ) = lb + (ub - lb) .* rand( 1, dim );  
    fit( i ) = fobj( x( i, : ) ) ;                       
end
pFit = fit;                       
pX = x; 
 XX=pX;    
[ fMin, bestI ] = min( fit );      % fMin denotes the global optimum fitness value
bestX = x( bestI, : );             % bestX denotes the global optimum position corresponding to fMin

 % Start updating the solutions.
for t = 1 : Max_iteration    
       
        [fmax,B]=max(fit);
        worse= x(B,:);   
       r2=rand(1);
 
  
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  for i = 1 : pNum
      if(r2<0.9)
          r1=rand(1);
          a=rand(1,1);
          if (a>0.1)
              a=1;
          else
              a=-1;
          end
          b = rand();
          x( i , : ) = pX(  i , :) + b *abs(pX(i , : )-worse) + a *0.1*(XX( i , :)); % Equation (1)
      else

          aaa= randperm(180,1);
          if ( aaa==0 ||aaa==90 ||aaa==180 )
              x(  i , : ) = pX(  i , :);
          end
          theta= aaa*pi/180;
          x(  i , : ) =pX(  i , :)+ atan(theta).*abs(pX(i , : )-XX( i , :));    % Equation (2)   1.有改进将tan 改为arctan

      end

      x(  i , : ) = Bounds( x(i , : ), lb, ub );
      fit(  i  ) = fobj( x(i , : ) );
  end
 [ fMMin, bestII ] = min( fit );      % fMin denotes the current optimum fitness value
  bestXX = x( bestII, : );             % bestXX denotes the current optimum position 

 R=1-t/Max_iteration;  
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 Xnew1 = bestXX.*(1-R);
 Xnew2 =bestXX.*(1+R);                    %%% Equation (3)
 Xnew1= Bounds( Xnew1, lb, ub );
 Xnew2 = Bounds( Xnew2, lb, ub );
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 Xnew11 = bestX.*(1-R);
 Xnew22 =bestX.*(1+R);                     %%% Equation (5)
 Xnew11= Bounds( Xnew11, lb, ub );
 Xnew22 = Bounds( Xnew22, lb, ub );
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
k = 5;
l = 2*rand()-1;
z = exp(k*cos(pi*(t/Max_iteration)));
    for i = ( pNum + 1 ) :12                  % Equation (4)
        x( i, : )=  bestXX+(exp(z*l) * cos(2*pi*l) * (rand(1,dim)).*(pX( i , : )-Xnew1)+(exp(z*l) * cos(2*pi*l) * rand(1,dim)).*(pX( i , : )-Xnew2));  % 2.此处有改进，受鲸鱼算法启发，引入可变螺旋策略
        x(i, : ) = Bounds( x(i, : ), Xnew1, Xnew2 );
        fit(i ) = fobj(  x(i,:) ) ;
    end
    k = 5;
    l = 2*rand()-1;
    z = exp(k*cos(pi*(t/Max_iteration)));
    for i = 13: 19                  % Equation (6)
        x( i, : ) =  exp(z*l) * cos(2*pi*l) * pX( i , : )+((randn(1)).*(pX( i , : )-Xnew11)+((rand(1,dim)).*(pX( i , : )-Xnew22)));  %有改进 螺旋策略
        x(i, : ) = Bounds( x(i, : ),lb, ub);
        fit(i ) = fobj(  x(i,:) ) ;
    end
  
  for j = 20 : N                 % Equation (7)
      beta = 2*rand();
      sigma_u = ((gamma(1+beta)*sin(pi*beta/2))/(gamma((1+beta)/2)*beta*2^(0.5*(beta-1))))^(1/beta);
      u = normrnd(0, sigma_u);
      v = rand();
      r5 = rand();
      levy = 0.01*u*r5/abs(v)^(1/beta);  % levy飞行 从92到97 均为levy飞行的内容
      x( j,: )=levy * bestX+randn(1,dim).*((abs(( pX(j,:  )-bestXX)))+(abs(( pX(j,:  )- bestX))))./2;    %此处公式  3.引入levy飞行
      x(j, : ) = Bounds( x(j, : ), lb, ub );
      fit(j ) = fobj(  x(j,:) ) ;
  end
   % Update the individual's best fitness vlaue and the global best fitness value
     XX=pX;
    for i = 1 : N 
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
 %% 4.改进点：基于迭代次数的t分布变异
   w1 = 0.5;w2 =0.1;
   p = w1-w2*(Max_iteration-t)/Max_iteration;%动态选择概率
   for j = 1:N
       if(p<rand)
          Temp = x( i, : ) + x( i, : )*trnd(i); %基于迭代次数的t分布变异
           %边界处理
           Temp(Temp>ub) = ub(Temp>ub);
           Temp(Temp<lb) = lb(Temp<lb);
           fitvalue = fobj(Temp);
           if(fitvalue <fit(j))
               x( i, : ) = Temp;
               fit(j) = fitvalue;
           end 
       end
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
function S = Boundss( SS, LLb, UUb)
  % Apply the lower bound vector
  temp = SS;
  I = temp < LLb;
  temp(I) = LLb(I);
  
  % Apply the upper bound vector 
  J = temp > UUb;
  temp(J) = UUb(J);
  % Update this new move 
  S = temp;
%---------------------------------------------------------------------------------------------------------------------------
