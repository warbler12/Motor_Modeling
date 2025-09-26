clear;clc;
%% Parameters
% 电路元件和机械部分的参数
global Udc psi_f Lq Rq J B 
Udc=200; psi_f=1; Lq=0.05; Rq=0.5; J=0.002; B=0.1;

% 滞环控制参数
global Ih Il I_lim w_stay w_lim
Ih=15; Il=14; I_lim=1; w_stay=8; w_lim=1;

%迭代步长h，电枢电压U，迭代过程的直流电源开关PWM电压变化情况U_all
global h U U_all
h=0.001; U=200;

%控制类型
global ctr  % 0--滞环控制  1--滑模控制 2--PID控制
ctr=0;

%下列参数为PID控制有关参数
%调节参数
global Kp Kd Ki
Kp=7.5; Kd=0.075; Ki=100;
%下列参数用于PID控制时，对可变电压用PWM模拟，PWM_T为PWM周期
global PWM_T
PWM_T=0.001;
if ctr>0
    h=0.0001; %对可变的U进行模拟时，RK法步长设置为小于PWM周期的十分之一
end

%% 迭代 x=RK4(f,t,x0)
%输入参数：f表示微分状态方程组；t表示迭代的时间，可以修改；x0表示电流i和转速w的初值
%输出参数：x矩阵每行表示迭代结果，第一列为电流，第二列为转速

t=0:h:2; %修改迭代的时间，此时为2s
U_all=zeros(length(t),1);
x = RK4(@(t,x) f1(t,x),t,[0,0]);

%绘制w变化曲线
subplot(3,1,1)
plot(t,x(:,2))
xlabel("time(s)")
ylabel("w(rad/s)")

%绘制给定w的曲线
w_base=zeros(length(t),1);
for i=1:length(t)
    if(mod(t(i),0.4)<0.2)
        w_base(i)=80;
    else
        w_base(i)=120;
    end
end
hold on
plot(t,w_base)

%绘制i变化曲线
subplot(3,1,2)
plot(t,x(:,1))
xlabel("time(s)")
ylabel("i(A)")

%绘制PWM电压
subplot(3,1,3);
plot(t,U_all);
xlabel("time(s)")
ylabel("U(V)")

%% 电机微分状态方程组
%x(1)--i,x(2)--w
function dxdt=f1(t,x)
    global Lq psi_f J B U Rq 
    dxdt=zeros(2,1);
    dxdt(1) = (U-x(2)*psi_f-Rq*x(1))/Lq;
    dxdt(2) = (psi_f*x(1)-B*x(2))/J;

    if (U==0)&&(x(1)==0)
        %这时电路断路，U=w*psi_f
        dxdt(1) = 0; %di/dt=0
        dxdt(2) = -B*x(2)/J; %dw/dt=-Bw/J
    end 
end

%% 迭代函数
function x=RK4(f,t,x0)
    global Udc  psi_f J Ih Il w_stay I_lim w_lim ctr U U_all h Kp  Ki Kd  PWM_T
    
    %确认输出x的维数
    n=length(t);
    sum_error=80;%记录误差积分值，用于PID调节的积分调节
    x=zeros(n,2);
    x(1,:)=x0;
    U_all(1)=U;
    
    %开始迭代
    for i=1:(n-1)
        %四阶龙格库塔法迭代求出x(i+1,:)
        k1=f(t(i),x(i,:));
        k2=f((t(i)+t(i+1))/2,x(i,:)+(k1.*(t(i+1)-t(i))/2)');
        k3=f((t(i)+t(i+1))/2,x(i,:)+(k2.*(t(i+1)-t(i))/2)');
        k4=f(t(i+1),x(i,:)+(k3.*(t(i+1)-t(i)))');
        k=(k1+2*k2+2*k3+k4)/6;
        x(i+1,:)=x(i,:)+(k.*(t(i+1)-t(i)))';
        
        %如果电流为零或负，则要对i进行修正，对w进行补偿
        if(x(i+1,1)<0)
            %对w补偿
            x(i+1,2)=x(i+1,2)+0.5*x(i+1,1)^2*h/(x(i,1)+abs(x(i+1,1)))*psi_f/J;
            %对i修正
            x(i+1,1)=0;
        end
   

        %电流滞环控制限流
        if x(i+1,1)>Ih
            I_lim=0;
        elseif x(i+1,1)<Il
            I_lim=1;
        end

        %滞环控制调节转速
        if(ctr==0)
           if (mod(t(i+1),0.4)<0.2) %前半周期
               if x(i+1,2)>(80+w_stay)
                   w_lim=0;
               elseif x(i+1,2)<(80-w_stay)
                   w_lim=1;
               end
           elseif (mod(t(i+1),0.4)>=0.2)
               if x(i+1,2)>(120+w_stay)
                   w_lim=0;
               elseif x(i+1,2)<(120-w_stay)
                   w_lim=1;
               end
           end 
           U=Udc*I_lim*w_lim;
        end

        %基于模型预测的滑模控制调节转速
        if(ctr==1)
            lam=0; % 滑模控制参数，需要根据实际系统进行调整
        
            % 预测下一步的转速
            if(mod(t(i+1),0.4)<0.2)
                w_pred = x(i,2)+0.2*(80-x(i,2)); % 根据当前转速预测未来一步的转速
            else
                w_pred = x(i,2)+0.2*(120-x(i,2));
            end
        
            S = w_pred-x(i+1,2); % 滑模面
        
            if(S>lam)
                w_lim=1;
            else
                w_lim=0;
            end
        
            U = Udc*I_lim*w_lim;
        end

        %PID控制调节转速
        if(ctr==2)
            if (mod(t(i+1),0.4)<0.2)
                sum_error=sum_error+80-x(i+1,2); %误差积分增加
                U=Kp*(80-x(i+1,2))+Ki*sum_error*h+Kd*(x(i,2)-x(i+1,2))/h;
            else
                sum_error=sum_error+120-x(i+1,2);
                U=Kp*(120-x(i+1,2))+Ki*sum_error*h+Kd*(x(i,2)-x(i+1,2))/h;
            end 
            %用直流电压源对U进行PWM模拟
            if(U<0)
                PWM_limit=0;
            else    
                if(mod(t(i+1),PWM_T)<PWM_T*U/Udc)
                    PWM_limit=1;
                else
                    PWM_limit=0;
                end
            end
            U=Udc*I_lim*PWM_limit;
        end
          
    U_all(i+1)=U; %本次迭代完成
    end
end
