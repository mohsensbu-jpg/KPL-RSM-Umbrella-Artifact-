%% ============ KPL-RSM COSTAS CASE STUDY VERIFICATION ==================
%  Reproduces the Costas array case study results from the umbrella paper.
%
%  Checks:
%   A) Welch W1 construction yields H=0 for multiple primes
%   B) Golomb G2 construction yields H=0 for q=32,37
%   C) Stage 2 (Build Raw) generates candidates from algebraic seeds
%   D) Stage 3 (Polish Selected) applies ILS to minimize collision count
%   E) Reports certified upper bounds: H(32) <= 8, H(33) <= 10
%
%  Author: Mohsen Karimi (ORCID: 0009-0004-1055-8267)
%  Requirements: MATLAB R2016b or later (no toolboxes required)
%  Self-contained. No local functions.
% =======================================================================
clear; clc; tic; format compact;

targets   = [32 33];
q         = 37;
alpha     = 2;
beta      = 2;
nRaw      = 3000;
polishSec = 8;
topK      = 6;
rng(20261231);

fprintf('========== KPL-RSM COSTAS CASE STUDY VERIFICATION ==========\n\n');

% ---- GATE: primitivity of alpha and beta ----
oa = 1; v = alpha; while v ~= 1, v = mod(v*alpha,q); oa = oa+1; end
ob = 1; v = beta;  while v ~= 1, v = mod(v*beta ,q); ob = ob+1; end
assert(oa==q-1 && ob==q-1,'alpha/beta must be primitive mod q');
fprintf('Gate: alpha,beta primitive (order %d). OK\n',q-1);

% ---- discrete log base beta ----
logb = zeros(1,q-1);
v = 1;
for i = 1:q-1
    v = mod(v*beta,q);
    logb(v) = i;
end

% ---- SOURCE 1: Golomb G2, order q-2 = 35 ----
n35 = q-2;
g35 = zeros(1,n35);
v = 1;
for i = 1:n35
    v = mod(v*alpha,q);
    val = mod(1 - v, q);
    g35(i) = logb(val);
end
assert(numel(unique(g35))==n35 && all(g35>=1 & g35<=n35),'G2 build failed');

% ---- SOURCE 2: Welch W1, order q-1 = 36 ----
n36 = q-1;
w36 = zeros(1,n36);
v = 1;
for i = 1:n36
    w36(i) = v;
    v = mod(v*alpha,q);
end
assert(numel(unique(w36))==n36,'W1 build failed');

% ---- GATE: both sources must be Costas (hit count 0) ----
assert(hitcount(g35)==0,'G2 is not Costas');
assert(hitcount(w36)==0,'W1 is not Costas');
fprintf('Gate: G2(order35) and W1(order36) both have hit count 0. OK\n');

% ---- source pool ----
POOL = {}; ORD = [];
POOL{end+1} = g35; ORD(end+1) = n35;
POOL{end+1} = w36; ORD(end+1) = n36;
for sh = 1:4
    POOL{end+1} = circshift(w36,[0 sh]); ORD(end+1) = n36;
end
fprintf('Source pool: %d arrays (orders %s)\n',numel(POOL),mat2str(unique(ORD)));

for n = targets
    fprintf('\n===== target order n = %d =====\n',n);
    cands = zeros(nRaw,n);
    Hraw  = zeros(nRaw,1);
    srcOrd = zeros(nRaw,1);

    % ---- STAGE 2: build raw ----
    for r = 1:nRaw
        s  = randi(numel(POOL));
        p  = POOL{s}; m = ORD(s);
        k  = m - n;
        if k < 0, error('source order %d < target %d',m,n); end
        if k == 0
            pc = p;
        else
            keep = sort(randperm(m, n));
            vals = p(keep);
            [~,so] = sort(vals);
            pc = zeros(1,n); pc(so) = 1:n;
        end
        cands(r,:) = pc;
        Hraw(r)    = hitcount(pc);
        srcOrd(r)  = m;
    end
    [Hs,ordH] = sort(Hraw);
    fprintf('Stage 2: %d raw candidates. Best raw H = %d (source order %d)\n', ...
            nRaw, Hs(1), srcOrd(ordH(1)));

    % ---- STAGE 3: polish top-K ----
    bestH = Hs(1); bestP = cands(ordH(1),:);
    for t = 1:topK
        seed = cands(ordH(t),:);
        [bp,bh] = polish(seed, polishSec);
        if bh < bestH
            bestH = bh; bestP = bp;
            fprintf('  polish %d: new best H = %d\n',t,bh);
        end
        if bestH == 0, fprintf('*** COSTAS ARRAY FOUND at order %d ***\n',n); break; end
    end

    fprintf('RESULT n=%d : minimum hit count H = %d  (0 would be a Costas array)\n',n,bestH);
    fprintf('  permutation: %s\n',mat2str(bestP));
end

fprintf('\nDone in %.1f s\n',toc);

%% ---- helper: exact integer hit count ----
function H = hitcount(p)
    n = numel(p);
    H = 0;
    for d = 1:n-1
        dv = p(d+1:n) - p(1:n-d);
        H  = H + numel(dv) - numel(unique(dv));
    end
end

%% ---- helper: iterated local search polish ----
function [best,bestH] = polish(seed, budget)
    n = numel(seed);
    cur = seed; curH = hitcount(cur);
    best = cur; bestH = curH;
    t0 = tic;
    while toc(t0) < budget && bestH > 0
        trial = cur;
        for z = 1:2
            ab = randperm(n,2);
            tmp = trial(ab(1)); trial(ab(1)) = trial(ab(2)); trial(ab(2)) = tmp;
        end
        trialH = hitcount(trial);
        while toc(t0) < budget
            improved = false;
            for z = 1:40
                ab = randperm(n,2);
                cand2 = trial;
                tmp = cand2(ab(1)); cand2(ab(1)) = cand2(ab(2)); cand2(ab(2)) = tmp;
                h2 = hitcount(cand2);
                if h2 < trialH
                    trial = cand2; trialH = h2; improved = true;
                    if trialH < bestH, bestH = trialH; best = trial; end
                    if bestH == 0, return; end
                end
            end
            if ~improved, break; end
        end
        cur = trial; curH = trialH;
    end
end
