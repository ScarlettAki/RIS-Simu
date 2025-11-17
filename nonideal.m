%%计算每个RIS单元的辐射图
% 角度和方向向量
theta_in=60; % ZOA入射角
theta_out_range = linspace(0, 90, 181); % 散射角
theta_target=30; % ZOD出射角
phi_in=40; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为0
phi_target=180;
phi=164/180*pi;
% 参数初始化
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
omega=2*pi*f; % 角频率
miu=4*pi*1e-7; % 真空磁导率
epsilon=8.854e-12; % 真空介电常数
eta=377;%自由空间波阻抗
k=2*pi/lambda; % 波数
RIS_size=32; % RIS阵列大小 (32x32元件)
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-(RIS_size+1)/2) * d; % 每个元件的x方向位置
dy=(y-(RIS_size+1)/2) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];


f_ris=zeros(1,length(theta_out_range));
Fvv=zeros(1,length(theta_out_range));
Fvh=zeros(1,length(theta_out_range));
Fhv=zeros(1,length(theta_out_range));
Fhh=zeros(1,length(theta_out_range));
Fv=zeros(1,length(theta_out_range));
Fh=zeros(1,length(theta_out_range));
Gain=zeros(1,length(theta_out_range));

for t = 1:length(theta_out_range)
    theta_out = theta_out_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);
    R_test=zeros(RIS_size,RIS_size);
    for i = 1:RIS_size
        for j = 1:RIS_size
            R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
            R_test(i,j) = exp(1j*phi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))*exp(1j*asin(func(phi_target-phi_in+1,theta_target*2+1)*sind(phi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
            eta_e=eta/cosd(theta_in);%垂直极化波
            R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
            R_real(i,j)=((1+R_test(i,j))*eta-(1-R_test(i,j))*eta_e)/((1+R_test(i,j))*eta+(1-R_test(i,j))*eta_e);
            fvv(i,j)=1j*((1+R_real(i,j))*cosd(theta_in)-(1-R_real(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fhv(i,j)=-1j*((1+R_real(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_real(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            % fvv(i,j)=1j*((1+R_test(i,j))*cosd(theta_in)-(1-R_test(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            % fhv(i,j)=-1j*((1+R_test(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_test(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            % Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            % Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            eta_e=eta*cosd(theta_in);%水平极化波
            R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
            R_real(i,j)=((1+R_test(i,j))*eta-(1-R_test(i,j))*eta_e)/((1+R_test(i,j))*eta+(1-R_test(i,j))*eta_e);
            fhh(i,j)=1j*((1+R_real(i,j))*cosd(theta_out)-(1-R_real(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fvh(i,j)=1j*((1+R_real(i,j))-(1-R_real(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            % fhh(i,j)=1j*((1+R_test(i,j))*cosd(theta_out)-(1-R_test(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            % fvh(i,j)=1j*((1+R_test(i,j))-(1-R_test(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            % Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            % Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
        end
    end
    Gain(t)=abs(Fvh(t)+Fhv(t)+Fvv(t)+Fhh(t));
    Fv(t)=abs(Fvv(t)+Fhv(t));
    Fh(t)=abs(Fhh(t)+Fvh(t));
    Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
    % Gain(t)=(abs(Fvh(t))+abs(Fhv(t))+abs(Fvv(t))+abs(Fhh(t)));
    % Fv(t)=(abs(Fvv(t))+abs(Fhv(t)));
    % Fh(t)=(abs(Fhh(t))+abs(Fvh(t)));


end


% figure;
plot(theta_out_range, 20 * log10(Gain));
hold on
xlabel('出射角度 \theta_{out} (°)');
ylabel('增益 (dB)');
title('非理想相位调制的辐射方向图');
grid on;

% figure;
% plot(theta_out_range,(Fv));
% hold on
% plot(theta_out_range,(Fh));
% legend('Non ideal vertical','Non ideal horizontal');
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('不同极化方向的辐射方向图');
% grid on;
% 
