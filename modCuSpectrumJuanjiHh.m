% 计算HH极化的海面电磁散射系数。专门处理HH极化；采用8次散射迭代 (n = 8)；计算双站散射（入射和散射方向不同）
% 基于微扰法(Perturbation Method) 或小斜率近似(Small Slope Approximation) 的海面电磁散射系数计算函数，专门处理HH极化。
function [sigmaDbAngleHh, sigma] = modCuSpectrumJuanjiHh(sr, thetaEiLo,thetaEs, phiEi, phiEs, ki, rmsSurface, powerSpectrum)
%   UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明
ur = 1;
kix = ki.*sin(thetaEiLo).*cos(phiEi);
kiy = ki.*sin(thetaEiLo).*sin(phiEi);
% kiy = 0;
kiz = ki.*cos(thetaEiLo);
ksx = ki.*sin(thetaEs).*cos(phiEs);
ksy = ki.*sin(thetaEs).*sin(phiEs);
% ksy = 0;
ksz = ki.*cos(thetaEs);
k5 = ksx-kix;
k6 = ksy - kiy;
k = (k5.^2 + k6.^2).^(1/2);
phi = atan2(k6, k5);
%% 计算电磁散射系数
Rhh = (cos(thetaEiLo) - sqrt(sr - (sin(thetaEiLo)).^2))./(cos(thetaEiLo) + sqrt(sr - (sin(thetaEiLo)).^2));
Rvv = (sr.*cos(thetaEiLo) - sqrt(sr - (sin(thetaEiLo)).^2))./(sr.*cos(thetaEiLo) + sqrt(sr - (sin(thetaEiLo)).^2));
R1 = (Rvv - Rhh)./2;

fhh = -2.*Rhh.*(sin(thetaEiLo).*sin(thetaEs) - (1+cos(thetaEiLo).*cos(thetaEs)).*cos(phiEs-phiEi))./(cos(thetaEiLo)+cos(thetaEs));
fvv = 2.*Rvv.*(sin(thetaEiLo).*sin(thetaEs) - (1+cos(thetaEiLo).*cos(thetaEs)).*cos(phiEs-phiEi))./(cos(thetaEiLo)+cos(thetaEs));
% 入射补偿场系数
FhhKiPart1 = -(sr*ur-(sin(thetaEiLo)).^2 - ur.*(cos(thetaEiLo)).^2).*(1+Rhh).^2./((ur.*cos(thetaEiLo)).^2.*cos(thetaEs));
FhhKiPart2 = sin(thetaEiLo).*(sin(thetaEs)-sin(thetaEiLo).*cos(phiEs-phiEi));
FhhKi = FhhKiPart1.*FhhKiPart2;
FvvKiPart1 = (sr*ur-(sin(thetaEiLo)).^2 - sr.*(cos(thetaEiLo)).^2).*(1+Rvv).^2./((sr.*cos(thetaEiLo)).^2.*cos(thetaEs));
FvvKiPart2 = sin(thetaEiLo).*(sin(thetaEs)-sin(thetaEiLo).*cos(phiEs-phiEi));
FvvKi = FvvKiPart1.*FvvKiPart2;
% 一些系数
s = sin(thetaEiLo);
ss = sin(thetaEs);
cs = cos(thetaEiLo);
css = cos(thetaEs);
sf = sin(phiEs-phiEi);
% sf = 0;
csf = cos(phiEs-phiEi);
sq = (ur*sr - (sin(thetaEiLo)).^2).^(1/2);
sqs = (ur*sr - (sin(thetaEs)).^2).^(1/2);
c1s = (csf - s.*ss)./(sq.*css);
c2s = s.*(ss - s.*csf)./css;
Tv = 1 + Rvv;
Tvm = 1 - Rvv;
Th = 1 + Rhh;
Thm = 1 - Rhh;
Tp = 1 + R1;
Tm = 1 - R1;

FvvKs = -(css.*Tvm - sqs.*Tv./sr).*(Tv.*csf + Tvm.*sr.*c1s) + (Tv.^2 - Tv.*Tvm.*css./sqs).*c2s;
FhhKs = (css.*Thm - sqs.*Th./ur).*(Th.*csf + Thm.*ur.*c1s) - (Th.^2 - Th.*Thm.*css./sqs).*c2s;

n =8;
part = 0;

for i = 1:n
    if i == 1
        powerSpectrumN = powerSpectrum;
    else
        powerSpectrumN = conv2(powerSpectrum, powerSpectrumN, 'same'); 
    end
% powerSpectrumSum = sum(powerSpectrumN(:));
% Ihh = abs(((2*k4*rmsSurface).^i).*fhh.*exp(-rmsSurface.^2.*(k4).^2) + (k4*rmsSurface).^i.*Fhh);
    Ihh = (ksz + kiz).^i.*fhh.*exp(-rmsSurface.^2.*(kiz.*ksz)) + (ksz.^i.*FhhKi + kiz.^i.*FhhKs)./2;
% Ihh = (ksz + kiz).^i.*fhh.*exp(-rmsSurface.^2.*(kiz.*ksz));
% Ihh = abs(((2*k2*rmsSurface).^i).*fhh.*exp(-rmsSurface.^2.*(k2).^2) );
    Ihh2 = (abs(Ihh)).^2;
    % rmsSurface.^(2*i)
    a = (Ihh2.*rmsSurface.^(2*i).*powerSpectrum)./factorial(i);
%     a = (rmsSurface.*(2*i).*Ihh2.*powerSpectrum)./factorial(i);
% a = (Ihh2.*powerSpectrumSum)./factorial(i);
%     a = (Ihh2.*powerSpectrumN)./factorial(i);
    part = a + part; 
    part1 = sum(part, 'all');
    % part = a; 
    % b = exp(-2.*(rmsSurface.^2).*k2.^2);
end

b = exp(-rmsSurface.^2.*(kiz.^2 + ksz.^2));
% scatterPart1 = (1./(4*pi))*ki.^2.*b.*part;
scatterPart1 = (1./2)*ki.^2.*b.*part;
scatterPart2 = 0;
% [scatterPart1,b,part] = scatter1(fhh, Fhh, ki, k2, n, rmsSurface, powerSpectrum);
% scatterPart2 = scatter2(fhh, Fhh, K, ki, k1, n, rmsSurface, (theta-thetaU), U10);

% sigmaScaPart1 = real(10*log10(scatterPart1));
% sigmaScaPart2 = real(10*log10(scatterPart2));
% sigma = sigmaScaPart1 + sigmaScaPart2;
% sigma = mean(sigma(:));
sigmaFinn = scatterPart1 + scatterPart2;

sigma = sum(sigmaFinn(:));
sigmaDb = 10.*log10(real(sigma));
sigmaDbAngleHh = sigmaDb;
end

