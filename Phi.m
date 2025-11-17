% h;

theta_in=60; % ZOA入射角
theta_out_range = linspace(0, 90, 181); % 散射角
theta_target=30; % ZOD出射角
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
k=2*pi/lambda; % 波数
RIS_size=4; % RIS阵列大小 (32x32元件)
% d=lambda/2; % RIS单元间距 (半波长)
d_ris=lambda/2; % RIS单元边长 
d=lambda/2; %RIS单元间距
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

%phi的影响
phi_range = linspace(0, 360, 181); %

f_ris=zeros(1,length(phi_range));
Fvv=zeros(1,length(phi_range));
Fvh=zeros(1,length(phi_range));
Fhv=zeros(1,length(phi_range));
Fhh=zeros(1,length(phi_range));
Fv=zeros(1,length(phi_range));
Fh=zeros(1,length(phi_range));
Gain=zeros(1,length(phi_range));

delta_phi=phi_out-phi_in;
CA=1j*((cosd(theta_in)+cosd(theta_out))*cosd(delta_phi)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(delta_phi)*(h_vh-h_hv))*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
A=(cosd(theta_out)+cosd(theta_in))*cosd(phi_out-phi_in);
B=(cosd(theta_in)-cosd(theta_out))*cosd(phi_out-phi_in);


%%%%%SMPA%%%%%%%%%
for t = 1:length(phi_range)
    phi=phi_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size
            
            R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
            theta_xy=phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-angle(h_vv)-pi/2+asin(B/A*sin(phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-angle(h_vv)-pi/2));
            R_ideal(i,j) = exp(1j*theta_xy);
            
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
    Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));

end
figure

hold on
grid on

plot(phi_range,20*log10(Gain));



%%%%SMGM%%%%%%%
Fvv=zeros(1,length(phi_range));
Fvh=zeros(1,length(phi_range));
Fhv=zeros(1,length(phi_range));
Fhh=zeros(1,length(phi_range));
Fv=zeros(1,length(phi_range));
Fh=zeros(1,length(phi_range));
Gain=zeros(1,length(phi_range));

for t = 1:length(phi_range)
    phi=phi_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size
           
            theta_xy=phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-angle(h_vv)-pi/2;
            R_ideal(i,j) = exp(1j*theta_xy);
            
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
    Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));

end
plot(phi_range,20*log10(Gain));



%%%%%%%%DMGM%%%%%%%%%%%%
Fvv=zeros(1,length(phi_range));
Fvh=zeros(1,length(phi_range));
Fhv=zeros(1,length(phi_range));
Fhh=zeros(1,length(phi_range));

Gain_c=zeros(1,length(phi_range));


for t = 1:length(phi_range)
    theta_out = theta_target;
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    phi=phi_range(t);
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);
    theta_xy= zeros(RIS_size,RIS_size);
    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size
            R_ideal(i,j) = exp(1j*phi/180*pi-1j*angle(CA)-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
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

    Gain_c(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));

end

plot(phi_range,20*log10(Gain_c));


%%%%%%%%%%%DMPA%%%%%%%%%%%%%
Fvv=zeros(1,length(phi_range));
Fvh=zeros(1,length(phi_range));
Fhv=zeros(1,length(phi_range));
Fhh=zeros(1,length(phi_range));

Gain=zeros(1,length(phi_range));


for t = 1:length(phi_range)
    theta_out = theta_target;
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    phi=phi_range(t);
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size
            [theta_xy]= count_theta_xy(theta_in,theta_target,phi_target-phi_in,phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
            R_ideal(i,j) = exp(1j*theta_xy);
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

    Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));

end

plot(phi_range,20*log10(Gain));

ylabel('Gain(dB)');
xlabel('\Phi (°)')
% legend('\theta_{x,y}=\Phi-\Delta\phi_{path}','\theta_{x,y}=-\Delta\phi_{path}, |h_{ris}|=\Sigma|C_A+C_Be^{j\Delta\phi_{path}}|','\theta_{x,y}=arg (Z-S_B)-arg (S_A)','Location','SouthEast');
legend('SMPA','SMGM','DMGM','DMPA','Location','SouthEast');
% legend('boxoff');

SA=1j*((cosd(theta_in)+cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
SB=1j*((cosd(theta_in)-cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh+h_hv))*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
sigpath=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end

phi_max=mod((angle(SB)+angle(sigpath))*180/pi,360);
phi_min=mod(phi_max+180,360);
xline(phi_max,'--r','HandleVisibility','off');
% xline(phi_min,'--b','HandleVisibility','off');
CA=0;
CB=0;
for i = 1:RIS_size
    for j = 1:RIS_size
        CA=CA+SA;
        CB=CB+SB*exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end
%hmax=sqrt(abs(CB)^2+abs(CA)^2+2*abs(CB)*abs(CA));
hmax=abs(SB)*abs(sigpath)+abs(CA);
%hmin=sqrt(abs(CB)^2+abs(CA)^2-2*abs(CB)*abs(CA));
% hmin=abs(-abs(CB)+abs(CA));
% yline(20*log10(hmax),'-.r','DisplayName','\Sigma|C_A|+|C_B||D|');
yline(20*log10(hmax),'-.r','DisplayName','DMGM&SMGM Max');
% yline(20*log10(hmin),'-.b','DisplayName','\Sigma|C_A|-|C_B||D|');


phi_max=mod((angle(SB)+angle(sigpath))*180/pi,360);
xline(phi_max,'--b','HandleVisibility','off');
% phi_min=mod((angle(SB)+angle(sigpath)+pi)*180/pi,360);
% xline(phi_min,'--g','HandleVisibility','off');
TA=0;
% for i = 1:RIS_size
%     for j = 1:RIS_size
%         TA=TA+sqrt(abs(SA)^2-imag(SB*exp(-1j*(angle(SB)+angle(sigpath)))*exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))))^2);
%     end
% end
for i = 1:RIS_size
    for j = 1:RIS_size
       TA=TA+sqrt(abs(SA)^2-abs(SB)^2*sin(-angle(sigpath)+2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))^2);
       % TA=TA+sqrt(abs(SA)^2-abs(SB)^2/2);
    end
end
Sphi=0;
for i = 1:RIS_size
    for j = 1:RIS_size
       Sphi=Sphi+exp(1j*asin(B/A*sin(angle(sigpath)+angle(SB)-angle(SA)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
    end
end
Dphi=0;
for i = 1:RIS_size
    for j = 1:RIS_size
       Dphi=Dphi+exp(1j*asin(abs(SB)/abs(SA)*sin(angle(sigpath)+angle(SB)-angle(SA)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
    end
end
hmax=abs(SB)*abs(sigpath)+abs(TA);
hmin=-abs(CB)+abs(TA);
% yline(20*log10(hmax),'-.m','DisplayName','\Sigma\surd(|C_A|^2-|C_B|^2sin^2(\Delta\phi_{path}-arg(D)))+|C_B||D|');
yline(20*log10(hmax),'-.m','DisplayName','DMPA Max');
% yline(20*log10(hmin),'-.g','DisplayName','\Sigma\surd(|C_A|^2-|C_B|^2sin^2(\Delta\phi_{path}-arg(D)))-|C_B||D|');

phi_max=mod((angle(SB)+angle(sigpath)+angle(h_vv)+pi/2-angle(SA))*180/pi,360);
xline(phi_max,'--b','HandleVisibility','off');

hmax=abs(abs(SB)*abs(sigpath)+abs(SA)*Sphi);
yline(20*log10(hmax),'-.b','DisplayName','SMPA Max');
hmax=abs(RIS_size*RIS_size*abs(SA)*sqrt(1-abs(SB)^2/2/abs(SA)^2)+abs(SB)*abs(sigpath));
yline(20*log10(hmax),'-.g','DisplayName','SMPA Max');

hmax=abs(RIS_size*RIS_size*abs(SA)*sqrt(1-abs(B)^2/2/abs(A)^2)+abs(SB)*abs(sigpath));
yline(20*log10(hmax),'-.g','DisplayName','SMPA Max');

% disp(B/A-abs(SB)/abs(SA))
