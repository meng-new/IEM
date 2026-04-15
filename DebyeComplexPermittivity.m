%计算不同频率下海水的复介电常数，这是电磁波在海面散射计算中的关键参数。
% 文件 DebyeComplexPermittivity.m
% @ZHL 2016.9.26
%
% 本函数用Debye方程计算海水复介电常数
%
function [PermittivityRel,PermittivityImg]=DebyeComplexPermittivity(EMFrequency)
%温度
T = 30;
%海水含盐浓度，每千克海水中含盐的重量
S_SW = 35;
%S_SW = 0.035;

epsilon_0 = 8.854e-12;

epsilon_SW0T0 = 87.134 - 1.949e-1*T - 1.276e-2*T^2 + 2.491e-4*T^3;
a_TSSW = 1.0 + 1.613e-5*T*S_SW - 3.656e-3*S_SW + 3.210e-5*S_SW^2 - 4.232e-7*S_SW^3;
epsilon_SW0 = epsilon_SW0T0*a_TSSW;

tau_SWT0 = (1.1109e-10 - 3.824e-12*T + 6.938e-14*T^2 - 5.096e-16*T^3)/(2*pi);
b_TSSW = 1.0 + 2.282e-5*T*S_SW - 7.638e-4*S_SW - 7.76e-6*S_SW^2 + 1.105e-8*S_SW^3;
tau_SW = tau_SWT0*b_TSSW;

sigma_i25SSW = S_SW*(0.18252 - 1.4619e-3*S_SW + 2.093e-5*S_SW^2 - 1.282e-7*S_SW^3);
delt = 25 - T;
phi = delt*(2.033e-2 + 1.266e-4*delt + 2.464e-6*delt^2 - S_SW*(1.849e-5 - 2.551e-7*delt + 2.551e-8*delt^2));
sigma_i = sigma_i25SSW*exp(-phi);

PermittivityRel = 4.9 + (epsilon_SW0 - 4.9)./(1 + (2*pi*EMFrequency*tau_SW).^2);
PermittivityImg = (2*pi*EMFrequency*tau_SW*(epsilon_SW0 - 4.9))./(1 + (2*pi*EMFrequency*tau_SW).^2) + sigma_i./(2*pi*epsilon_0*EMFrequency);
end
