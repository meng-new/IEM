% 修复说明 —— modCuSpectrumJuanjiHh_fixed.m
% 【Bug 3】原始版本在 IEM 级数展开的循环中，计算了 powerSpectrumN
%   （第 i 阶谱卷积），但求和项 a 仍使用 powerSpectrum（一阶谱），
%   导致所有高阶项都等同于一阶，级数展开退化。
%   修复：将 a 中的 powerSpectrum 改为 powerSpectrumN。
%
% 其余逻辑与原函数相同，仅函数名添加 _fixed 后缀以便区分。
%
% 函数说明：基于 IEM（积分方程方法）/ 小斜率近似计算 HH 极化后向散射系数
%           n=8 阶级数展开，支持双站散射（入射方向与散射方向可不同）

function [sigmaDbAngleHh, sigma] = modCuSpectrumJuanjiHh_fixed(sr, thetaEiLo, thetaEs, ...
                                    phiEi, phiEs, ki, rmsSurface, powerSpectrum)

ur = 1;

kix = ki .* sin(thetaEiLo) .* cos(phiEi);
kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
kiz = ki .* cos(thetaEiLo);
ksx = ki .* sin(thetaEs)   .* cos(phiEs);
ksy = ki .* sin(thetaEs)   .* sin(phiEs);
ksz = ki .* cos(thetaEs);

k5  = ksx - kix;
k6  = ksy - kiy;
k   = (k5.^2 + k6.^2).^(1/2);
phi = atan2(k6, k5);

%% 菲涅耳反射系数
Rhh = (cos(thetaEiLo) - sqrt(sr - (sin(thetaEiLo)).^2)) ./ ...
      (cos(thetaEiLo) + sqrt(sr - (sin(thetaEiLo)).^2));
Rvv = (sr .* cos(thetaEiLo) - sqrt(sr - (sin(thetaEiLo)).^2)) ./ ...
      (sr .* cos(thetaEiLo) + sqrt(sr - (sin(thetaEiLo)).^2));
R1  = (Rvv - Rhh) ./ 2;

%% Kirchhoff 核函数
fhh = -2 .* Rhh .* (sin(thetaEiLo) .* sin(thetaEs) - ...
       (1 + cos(thetaEiLo) .* cos(thetaEs)) .* cos(phiEs - phiEi)) ./ ...
      (cos(thetaEiLo) + cos(thetaEs));

%% 补充核函数（来自入射方向的高阶贡献）
FhhKiPart1 = -(sr*ur - (sin(thetaEiLo)).^2 - ur .* (cos(thetaEiLo)).^2) .* ...
              (1 + Rhh).^2 ./ ((ur .* cos(thetaEiLo)).^2 .* cos(thetaEs));
FhhKiPart2 = sin(thetaEiLo) .* (sin(thetaEs) - sin(thetaEiLo) .* cos(phiEs - phiEi));
FhhKi      = FhhKiPart1 .* FhhKiPart2;

%% 补充核函数（来自散射方向的高阶贡献）
s   = sin(thetaEiLo);
ss  = sin(thetaEs);
cs  = cos(thetaEiLo);
css = cos(thetaEs);
csf = cos(phiEs - phiEi);
sq  = (ur * sr - (sin(thetaEiLo)).^2).^(1/2);
sqs = (ur * sr - (sin(thetaEs)).^2).^(1/2);
c1s = (csf - s .* ss) ./ (sq .* css);
c2s = s .* (ss - s .* csf) ./ css;

Tv  = 1 + Rvv;
Tvm = 1 - Rvv;
Th  = 1 + Rhh;
Thm = 1 - Rhh;

FhhKs = (css .* Thm - sqs .* Th ./ ur) .* (Th .* csf + Thm .* ur .* c1s) - ...
        (Th.^2 - Th .* Thm .* css ./ sqs) .* c2s;

%% IEM 级数展开（n=8 阶）
% ------------------------------------------------------------------
% 【Bug 3 修复】：原代码在 a 的赋值中使用 powerSpectrum（始终为一阶），
% 导致高阶项退化。修复后使用 powerSpectrumN（第 i 阶谱的 i 次卷积）。
% ------------------------------------------------------------------
n    = 8;
part = 0;

for i = 1:n
    if i == 1
        powerSpectrumN = powerSpectrum;
    else
        % 第 i 阶：(i-1) 阶结果与原始谱再卷积一次
        powerSpectrumN = conv2(powerSpectrum, powerSpectrumN, 'same');
    end
    
    % IEM 核函数加权项
    Ihh  = (ksz + kiz).^i .* fhh .* exp(-rmsSurface.^2 .* (kiz .* ksz)) + ...
           (ksz.^i .* FhhKi + kiz.^i .* FhhKs) ./ 2;
    Ihh2 = (abs(Ihh)).^2;
    
    % 【修复】使用 powerSpectrumN 而非 powerSpectrum
    a    = (Ihh2 .* rmsSurface.^(2*i) .* powerSpectrumN) ./ factorial(i);
    part = a + part;
end

b            = exp(-rmsSurface.^2 .* (kiz.^2 + ksz.^2));
scatterPart1 = (1/2) .* ki.^2 .* b .* part;

sigma        = sum(scatterPart1(:));
sigmaDb      = 10 .* log10(real(sigma));
sigmaDbAngleHh = sigmaDb;

end