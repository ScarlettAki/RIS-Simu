%%计算每个RIS单元的辐射图
% 角度和方向向量
theta_in=30; % ZOA入射角
theta_out_range = linspace(0, 89, 179); % 散射角
theta_target=50; % ZOD出射角
phi_in=0; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为0
phi_target=180;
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
p1='v';%假设平行极化波

% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-(RIS_size+1)/2) * d; % 每个元件的x方向位置
dy=(y-(RIS_size+1)/2) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

%电场水平极化方向和垂直极化方向
n=[0,0,1];
E_in_v=cross(r_in,n);
E_in_h=cross(r_in,E_in_v);

%定义入射电场强度
E_mag=1; % 幅值为1
if p1=="v" % 入射信号垂直极化
    E_in=E_mag*E_in_v;
elseif p1=="h" % 入射信号水平极化
    E_in=E_mag*E_in_h;%水平极化电场
end

H_in = cross(r_in, E_in) / eta; % 入射磁场强度

% 计算非理想相位调制公式 (2)
R_real=zeros(RIS_size,RIS_size);
R_ideal = zeros(RIS_size,RIS_size);
for i=1:RIS_size
    for j=1:RIS_size
        % 理想相位调制
        R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
        % 非理想修正 
        if p1=="v" % 入射信号垂直极化
            eta_e=eta/cosd(theta_in); 
        elseif p1=="h" % 入射信号水平极化
            eta_e=eta*cosd(theta_in); 
        end
        R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
         R_real(i,j)=R_ideal(i,j);
    end
end

Fvv=zeros(1,length(theta_out_range));
Fvh=zeros(1,length(theta_out_range));
Fhv=zeros(1,length(theta_out_range));
Fhh=zeros(1,length(theta_out_range));
Gain=zeros(1,length(theta_out_range));

for t = 1:length(theta_out_range)
    theta_out = theta_out_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    o=10*r_out;
    R = zeros(RIS_size,RIS_size);
    fvv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    if p1=="v" % 入射信号垂直极化
        for i = 1:RIS_size
            for j = 1:RIS_size
                R(i,j) = sqrt((o(1)-dx(i,j))^2 + (o(2)-dy(i,j))^2 + o(3)^2);
                fv=lambda/4*(-1j*omega*miu*(1-R_real(i,j))*[-H_in(2),H_in(1),0]+(1+R_real(i,j))*(-2j*R(i,j)*pi/lambda-1)/R(i,j)^2*[0,0,E_in(2)*dy(i,j)+E_in(1)*(o(1)+dx(i,j))]);      
                fvv(i,j)=fv(2);
                fvh(i,j)=fv(1)*(cosd(theta_out))+fv(3)*(-sind(theta_out));
                Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            end
        end
        Gain(t)=sqrt((real(Fvv(t)))^2+(imag(Fvv(t)))^2+(imag(Fvh(t)))^2+(real(Fvh(t)))^2);
    elseif p1=="h" % 入射信号水平极化
        
        for i = 1:RIS_size
            for j = 1:RIS_size
                R(i,j) = sqrt((o(1)-dx(i,j))^2 + (o(2)-dy(i,j))^2 + o(3)^2);
                fh=lambda/4*(-1j*omega*miu*(1-R_real(i,j))*[-H_in(2),H_in(1),0]+(1+R_real(i,j))*(-2j*R(i,j)*pi/lambda-1)/R(i,j)^2*[0,0,E_in(2)*dy(i,j)+E_in(1)*(o(1)+dx(i,j))]);
                fhv(i,j)=fh(2);
                fhh(i,j)=fh(1)*(cosd(theta_out))+fh(3)*(-sind(theta_out));
                Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            end
        end
        Gain(t)=sqrt((real(Fhv(t)))^2+(imag(Fhv(t)))^2+(imag(Fhh(t)))^2+(real(Fhh(t)))^2);
    end
end


figure;
plot(theta_out_range, 20 * log10(Gain));
hold on
xlabel('出射角度 \theta_{out} (°)');
ylabel('增益 (dB)');
title('辐射方向图');
grid on;