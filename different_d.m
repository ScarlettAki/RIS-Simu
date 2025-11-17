%%计算每个RIS单元的辐射图
% 角度和方向向量
theta_in=60; % ZOA入射角
theta_out_range = linspace(0, 90, 181); % 观测角
theta_target=30; % 目标角
phi_in=10; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为180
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
d_ris=0.025; % RIS单元边长
d_range=[lambda/4,lambda/2,lambda,2*lambda]; %RIS单元间距


% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

figure
for d_idx = 1:length(d_range)
    d=d_range(d_idx);

    % RIS_size=64/d*d_ris;

    % 初始化RIS元件的相位调制矩阵
    [x,y]=meshgrid(1:RIS_size,1:RIS_size);
    dx=(x-1) * d; % 每个元件的x方向位置
    dy=(y-1) * d; % 每个元件的y方向位置
    dz=zeros(size(dx)); % 假设RIS在平面上

    sigpath=0;
    delpath=zeros(RIS_size,RIS_size);
    for i = 1:RIS_size
        for j = 1:RIS_size
            delpath(i,j)=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
            sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
        end
    end

    CA=1j*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv));
    CB=1j*((cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh+h_hv));

    phi=angle(CB)+angle(sigpath)+angle(h_vv)-angle(CA)+pi/2;
    A=(cosd(theta_target)+cosd(theta_in))*cosd(phi_out-phi_in);
    B=(cosd(theta_in)-cosd(theta_target))*cosd(phi_out-phi_in);

    Fvv=zeros(1,length(theta_out_range));
    Fvh=zeros(1,length(theta_out_range));
    Fhv=zeros(1,length(theta_out_range));
    Fhh=zeros(1,length(theta_out_range));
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
        for i = 1:RIS_size
            for j = 1:RIS_size
                %%%%%%%%%%%%%DM_PA%%%%%%%%%%%%%
                [theta_xy]= count_theta_xy(theta_in,theta_target,phi_target-phi_in,phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
                R_ideal(i,j) = exp(1j*theta_xy);

                %%%%%%%%%%%%%DM_GM%%%%%%%%%%%%%
                % R_ideal(i,j) = exp(1j*angle(CB)+1j*angle(sigpath)-1j*angle(CA)-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));


                fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


                fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            end
        end

        Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t))/(pi*4*2*d_ris*d_ris/lambda/lambda);

    end
    line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName',['d=',num2str(d/lambda),'\lambda']);
    hold on
end


%
% figure;
%line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName',['RIS size=',num2str(RIS_size),',\theta_{in}=',num2str(theta_in),',\theta_{target}=',num2str(theta_target)]);
% line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName',['RIS size=',num2str(RIS_size),',\theta_{in}=',num2str(theta_in)]);
grid on
xlabel('\theta_{out} (°)');
ylabel('Gain (dB)');

lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName},'Location','SouthEast');
