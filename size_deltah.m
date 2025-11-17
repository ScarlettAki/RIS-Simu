h;%函数：获得随机的h

rissize=100;

ris_range = linspace(1, rissize,rissize);
hmax_gm=zeros(1,rissize);

hmax_pa=zeros(1,rissize);


for t=1:rissize
    theta_in=60; % ZOA入射角
    theta_out =30; % 散射角
    theta_target=30; % ZOD出射角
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
    k=2*pi/lambda; % 波数
    RIS_size=t; % RIS阵列大小 (32x32元件)
    d=lambda/2; % RIS单元间距 (半波长)
    % 初始化RIS元件的相位调制矩阵
    [x,y]=meshgrid(1:RIS_size,1:RIS_size);
    dx=(x-1) * d; % 每个元件的x方向位置
    dy=(y-1) * d; % 每个元件的y方向位置
    dz=zeros(size(dx)); % 假设RIS在平面上

    % 定义入射/目标方向向量
    r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
    r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

    CA=((cosd(theta_in)+cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
    CB=((cosd(theta_in)-cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh+h_hv))*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
    sigpath=0;
    for i = 1:RIS_size
        for j = 1:RIS_size
            sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
        end
    end

    hmax_gm(t)=RIS_size*RIS_size*abs(CA)+abs(CB)*abs(sigpath);


    SA=0;
    for i = 1:RIS_size
        for j = 1:RIS_size
            SA=SA+sqrt(abs(CA)^2-abs(CB)^2*sin(-angle(sigpath)+2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))^2);
        end
    end
    hmax_pa(t)=abs(CB)*abs(sigpath)+abs(SA);
end

figure;
plot(ris_range,20*log10(hmax_gm));

hold on
plot(ris_range,20*log10(hmax_pa));

legend('GM','PA');



figure;

plot(ris_range,(hmax_gm));
hold on

plot(ris_range,(hmax_pa));

legend('GM','PA');



% figure;
% plot(ris_range,20*log10(hmax2)-20*log10(hris));
% hold on
% % plot(ris_range,log10(hris)-log10(hris));
% plot(ris_range,20*log10(hmax1)-20*log10(hris));
% % plot(ris_range,log10(hmin2)-log10(hris));
% legend('Optimal Max-Ideal','Simplified Max-Ideal');
% grid on;
% xlabel('RIS size'); ylabel('\Delta Gain(dB)');
%
% figure;
% plot(ris_range,hmax2-hris);
% hold on
% % plot(ris_range,hmin1-hris);
% plot(ris_range,hmax1-hris);
% % plot(ris_range,hmin2-hris);
% legend('Optimal Max-Simple','Aligned Max-Simple');
% grid on;
% xlabel('RIS size'); ylabel('\Delta Gain');
%
