function [INDX, Wei] = PatchSearch_GRRI(X, Row, Col, Off, Nv, S, I, hp)

[N, M] = size(I);
Dim2 = size(X, 2);

% ===== 新增参数 =====
h2 = 0.2;             % SSIM差异控制参数
rangeThreshold = 0.80; % 相对动态范围阈值
useRangeMask = true;  % 第一阶段先关闭掩码

% ===== 1. 搜索区域 =====
rmin = max(Row-S, 1);
rmax = min(Row+S, N);
cmin = max(Col-S, 1);
cmax = min(Col+S, M);

idx = I(rmin:rmax, cmin:cmax);
idx = idx(:);

B = double(X(idx, :));
v = double(X(Off, :));

% ===== 2. 原始欧氏距离 =====
dis = mean((B - v).^2, 2);

% 保留原有选块机制
[~, ind] = sort(dis, 'ascend');

Nv = min(Nv, numel(ind));
selected = ind(1:Nv);

INDX = idx(selected);

P = B(selected, :);

% ===== 3. 计算SSIM =====
% 使用整块统计量，避免窗口过小的问题

mu_v = mean(v);
mu_p = mean(P, 2);

vc = v - mu_v;
pc = P - mu_p;

var_v = mean(vc.^2);
var_p = mean(pc.^2, 2);

cov_vp = mean(pc .* vc, 2);

% 用当前候选块的强度尺度定义稳定常数
localScale = max(abs([v(:); P(:)]));
localScale = max(localScale, 1e-8);

C1 = (0.01 * localScale)^2;
C2 = (0.03 * localScale)^2;

ssimVal = ((2*mu_v.*mu_p + C1) .* ...
           (2*cov_vp + C2)) ./ ...
          ((mu_v^2 + mu_p.^2 + C1) .* ...
           (var_v + var_p + C2));

ssimVal = max(-1, min(1, ssimVal));

% ===== 4. 混合相似度加权 =====
% 欧氏距离项保持与原代码一致
distTerm = dis(selected) / hp;

% SSIM差异项
ssimTerm = (1 - ssimVal) / h2;

logWei = -distTerm - ssimTerm;

% ===== 5. 可选动态范围掩码 =====
if useRangeMask

    range_v = max(v) - min(v);
    range_p = max(P, [], 2) - min(P, [], 2);

    rangeDiff = abs(range_p - range_v) ./ ...
        (max(range_p, range_v) + 1e-8);

    mask = rangeDiff <= rangeThreshold;

    % 防止所有候选块都被排除
    if ~any(mask)
        mask(1) = true;
    end

    logWei(~mask) = -Inf;
end

% ===== 6. 数值稳定的权重归一化 =====
logWei = logWei - max(logWei);

wei = exp(logWei);

Wei = wei / (sum(wei) + eps);

end

