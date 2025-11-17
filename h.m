% ka=10^(normrnd(7,3)/10);
% phi_vt=2*pi*rand()-pi;
% phi_vr=2*pi*rand()-pi;
% phi_ht=2*pi*rand()-pi;
% phi_hr=2*pi*rand()-pi;
% 
% 
% a_vt=abs(randn());
% a_vr=abs(randn());
% a_ht=abs(randn());
% a_hr=abs(randn());
% 
% % a_vt=1;
% % a_vr=1;
% % a_ht=1;
% % a_hr=1;
% 
% % h_vv=exp(1j*phi_vv);
% % h_vh=sqrt(1/ka)*exp(1j*phi_vh);
% % h_hv=sqrt(1/ka)*exp(1j*phi_hv);
% % h_hh=exp(1j*phi_hh);
% 
% h_vt=a_vt*exp(1j*phi_vt);
% h_vr=a_vr*exp(1j*phi_vr);
% h_ht=a_ht*exp(1j*phi_ht);
% h_hr=a_hr*exp(1j*phi_hr);
% 


h_vt = randn() + 1j*randn();  % 复高斯，幅度为瑞利
h_vr = randn() + 1j*randn();
h_ht=randn() + 1j*randn();
h_hr=randn() + 1j*randn();

h_vv=h_vt*h_vr;
h_vh=h_vt*h_hr;
h_hv=h_ht*h_vr;
h_hh=h_ht*h_hr;



