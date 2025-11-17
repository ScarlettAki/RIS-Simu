theta_in=10; % ZOA入射角
theta_target_range = linspace(0, 90, 31); % 散射角
phi_in=45; % AOA方位角假设为0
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
RIS_size=8; % RIS阵列大小 (32x32元件)
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
delta_phi=phi_out-phi_in;
CA=1j*((cosd(theta_in)+cosd(theta_out))*cosd(delta_phi)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(delta_phi)*(h_vh-h_hv));


%phi的影响
phi_range = linspace(0, 360, 31); %

Fvv=zeros(length(theta_target_range),length(phi_range));
Fvh=zeros(length(theta_target_range),length(phi_range));
Fhv=zeros(length(theta_target_range),length(phi_range));
Fhh=zeros(length(theta_target_range),length(phi_range));

Gain_c=zeros(length(theta_target_range),length(phi_range));
for u=1:length(theta_target_range)
for t = 1:length(phi_range)
    theta_target=theta_target_range(u);
    theta_out = theta_target;
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
    phi=phi_range(t);
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);
    theta_xy= zeros(RIS_size,RIS_size);
    for i = 1:RIS_size
        for j = 1:RIS_size
            % cor=exp(1j*asin(func(phi_target-phi_in+1,theta_target*2+1)*sind(phi-360/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
            % R_ideal(i,j) = exp(1j*phi/180*pi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))*cor/abs(cor);
            % 
            % [theta_xy(i,j)] =count_theta_xy(theta_in,theta_out,phi_out-phi_in,phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
            % R_ideal(i,j) = exp(1j*theta_xy(i,j));
            R_ideal(i,j) = exp(1j*phi/180*pi-1j*angle(CA)-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fhh(t,u) = Fhh(t,u)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t,u) = Fvh(t,u)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fvv(t,u) = Fvv(t,u)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t,u) = Fhv(t,u)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
        end
    end

    Gain_c(t,u)=abs(h_vh*Fvh(t,u)+h_hv*Fhv(t,u)+h_vv*Fvv(t,u)+h_hh*Fhh(t,u));
    % Gain(t)=abs(Fvh(t)+Fhv(t)+Fvv(t)+Fhh(t));
    %Gain(t)=abs(h_vv*Fvv(t));

end
end

figure;
surf(theta_target_range,phi_range,20*log10(Gain_c));
shading interp
colormap jet
colorbar
% clim([-1 1]);
xlabel('theta_target');
ylabel('phi')
% 
% xl=strings(1,181);
% yl=strings(181,1);
% xidx=1:10:181;
% yidx=1:10:181;
% xl(xidx)=string(round(delta_phi_range(xidx),2));
% yl(yidx)=string(round(theta_out_range(yidx),2));
% colorlimits=[-1,1];
% figure;
% hm=heatmap(real(func),'ColorLimits',colorlimits);
% hm.GridVisible='off';
% hm.Colormap=jet;
% hm.XLabel='delta_phi';
% hm.YLabel='theta_out';
% hm.XDisplayLabels=xl;
% hm.YDisplayLabels=yl;

hold on



Fvv=zeros(length(theta_target_range),length(phi_range));
Fvh=zeros(length(theta_target_range),length(phi_range));
Fhv=zeros(length(theta_target_range),length(phi_range));
Fhh=zeros(length(theta_target_range),length(phi_range));

Gain=zeros(length(theta_target_range),length(phi_range));

for u=1:length(theta_target_range)
for t = 1:length(phi_range)
    theta_target=theta_target_range(u);
    theta_out = theta_target;
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
    phi=phi_range(t);
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size

            R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fhh(t,u) = Fhh(t,u)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t,u) = Fvh(t,u)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            Fvv(t,u) = Fvv(t,u)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t,u) = Fhv(t,u)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
        end
    end

    Gain(t,u)=abs(h_vh*Fvh(t,u)+h_hv*Fhv(t,u)+h_vv*Fvv(t,u)+h_hh*Fhh(t,u));
    % Gain(t)=abs(Fvh(t)+Fhv(t)+Fvv(t)+Fhh(t));
    %Gain(t)=abs(h_vv*Fvv(t));

end
end

surf(theta_target_range,phi_range,20*log10(Gain));
legend('\theta_{x,y}=arg (Z-S_B)-arg (S_A)','\theta_{x,y}=-\Delta\phi_{path}','Location','SouthEast');
figure
surf(theta_target_range,phi_range,20*log10(Gain_c)-20*log10(Gain));
shading interp
colormap jet
colorbar
xlabel(['\theta_{target}']);
ylabel('\Phi')
zlabel('\Delta Gain(dB)')
hold on
% surf(theta_target_range,phi_range,zeros(length(phi_in_range),length(phi_range)));