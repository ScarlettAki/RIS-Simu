
theta_in=15; % ZOA入射角
% theta_out_range = linspace(0, 90, 181); % 散射角
theta_target=50; % ZOD出射角
theta_out = theta_target;
phi_in=10; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为0
phi_target=180;
% 参数初始化
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
omega=2*pi*f; % 角频率
miu=4*pi*1e-7; % 真空磁导率
epsilon=8.854e-12; % 真空介电常数
eta=377;%自由空间波阻抗
% k=2*pi/lambda; % 波数
RIS_size=32; % RIS阵列大小 (32x32元件)
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上
kappa=2j*pi*d*d/lambda/lambda*sinc(d/lambda*(sind(theta_out)*sind(phi_out)+sind(theta_in)*sind(phi_in)))*sinc(d/lambda*(sind(theta_out)*cosd(phi_out)+sind(theta_in)*cosd(phi_in)));

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];



%%和phi的关系
%phi的影响
phi_range = linspace(0, 360, 181); %
R_ideal = zeros(RIS_size,RIS_size);




figure;%单极化
hold on
%最优相位对齐
Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            delta_phi=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            theta_xy=phi-delta_phi-angle(h_vv)-pi/2+asin((cosd(theta_in)-cosd(theta_out))/(cosd(theta_in)+cosd(theta_out))*sin(phi-delta_phi));
            R_ideal(i,j) = exp(1j*theta_xy);
            t_xy=h_vv*kappa*exp(1j*delta_phi)*1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));

%简单相位对齐
Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            delta_phi=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            theta_xy=phi-delta_phi;
            R_ideal(i,j) = exp(1j*theta_xy);
            t_xy=h_vv*kappa*exp(1j*delta_phi)*1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));
%理想相位对齐

Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            delta_phi=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            theta_xy=-delta_phi;
            R_ideal(i,j) = exp(1j*theta_xy);
            t_xy=h_vv*kappa*exp(1j*delta_phi)*1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));

legend('Optimal','Simplified', 'Ideal');
title('Single-polarized');
grid on
ylabel('Gain(dB)');
xlabel('\Phi (°)')


figure;%aparture
hold on

%最优相位对齐
Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            CA=1j*((cosd(theta_in)+cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
            theta_xy=phi-delta_phi-angle(CA);
            R_ideal(i,j) = exp(1j*theta_xy);
            fhh=1j*((R_ideal(i,j))*cosd(theta_out)-(-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvh=1j*((R_ideal(i,j))-(-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvv=1j*((R_ideal(i,j))*cosd(theta_in)-(-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fhv=-1j*((R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            t_xy=(h_vv*fvv+h_vh*fvh+h_hv*fhv+h_hh*fhh)*exp(1j*delta_phi);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));


%简单相位对齐（不考虑信道带来的相位偏移
Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            delta_phi=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            theta_xy=phi-delta_phi;
            R_ideal(i,j) = exp(1j*theta_xy);
            fhh=1j*((R_ideal(i,j))*cosd(theta_out)-(-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvh=1j*((R_ideal(i,j))-(-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvv=1j*((R_ideal(i,j))*cosd(theta_in)-(-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fhv=-1j*((R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            t_xy=(h_vv*fvv+h_vh*fvh+h_hv*fhv+h_hh*fhh)*exp(1j*delta_phi);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));

%理想相位对齐

Gain=zeros(1,length(phi_range));
for t = 1:length(phi_range)
    phi=phi_range(t)/360*2*pi;
    for i = 1:RIS_size
        for j = 1:RIS_size
            delta_phi=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            theta_xy=-delta_phi;
            R_ideal(i,j) = exp(1j*theta_xy);
            fhh=1j*((R_ideal(i,j))*cosd(theta_out)-(-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvh=1j*((R_ideal(i,j))-(-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fvv=1j*((R_ideal(i,j))*cosd(theta_in)-(-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            fhv=-1j*((R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d/lambda)*pi*2*d*d/lambda/lambda;
            t_xy=(h_vv*fvv+h_vh*fvh+h_hv*fhv+h_hh*fhh)*exp(1j*delta_phi);
            Gain(t)=Gain(t)+t_xy;
        end
    end
end
plot(phi_range,20*log10(abs(Gain)));
legend('Optimal','Simplified', 'Ideal');
grid on
title('Aparture');
ylabel('Gain(dB)');
xlabel('\Phi (°)')







%% 和size的关系
rissize=100;

ris_range = linspace(1, rissize,rissize);
hmax1=zeros(1,rissize);
hmin1=zeros(1,rissize);
hris=zeros(1,rissize);
hmax2=zeros(1,rissize);
hmin2=zeros(1,rissize);

for t=1:rissize

RIS_size=t; % RIS阵列大小 (32x32元件)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

SA=((cosd(theta_in)+cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
SB=((cosd(theta_in)-cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh+h_hv))*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
sigpath=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end

CA=0;
CB=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        CA=CA+SA;
        CB=CB+SB*exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end

hmax1(t)=abs(CB)+abs(CA);
hmin1(t)=abs(-abs(CB)+abs(CA));


TA=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        TA=TA+sqrt(abs(SA)^2-abs(SB)^2*sin(-angle(sigpath)+2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))^2);
    end
end

hmax2(t)=abs(CB)+abs(TA);
hmin2(t)=-abs(CB)+abs(TA);

hi=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        hi=hi+SA+SB*exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end
hris(t)=abs(hi);

end

figure;
plot(ris_range,(hmax2));

hold on
plot(ris_range,(hmax1));
% plot(ris_range,log10(hmin1));
plot(ris_range,(hris));
legend('Optimal Max','Simplified Max', 'Ideal');
xlabel('RIS size');ylabel('Gain');

figure;
plot(ris_range,20*log10(hmax2));

hold on
plot(ris_range,20*log10(hmax1));
% plot(ris_range,log10(hmin1));
plot(ris_range,20*log10(hris));

% plot(ris_range,log10(hmin2));
legend('Optimal Max','Simplified Max', 'Ideal');
xlabel('RIS size');ylabel('Gain(dB)');


figure;
plot(ris_range,20*log10(hmax2)-20*log10(hris));
hold on
plot(ris_range,20*log10(hmax1)-20*log10(hris));
legend('Optimal Max-Ideal','Simplified Max-Ideal');
grid on;
xlabel('RIS size'); ylabel('\Delta Gain(dB)');


% figure;
% plot(ris_range,20*log10(hmax2-hris));
% hold on
% plot(ris_range,20*log10(hmax1-hris));
% legend('Optimal Max-Ideal','Simplified Max-Ideal');
% grid on;
% xlabel('RIS size'); ylabel('\Delta Gain(dB)');
% 


figure;
plot(ris_range,hmax2-hris);
hold on
% plot(ris_range,hmin1-hris);
plot(ris_range,hmax1-hris);
% plot(ris_range,hmin2-hris);
legend('Optimal Max-Ideal','Simplified Max-Ideal');
grid on;
xlabel('RIS size'); ylabel('\Delta Gain');

