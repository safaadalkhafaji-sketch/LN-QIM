%% ======================================================================
%  Extra valumetric attacks on FINISHED runs of watermark_eval.m (v6)
%  No re-run needed: for every results_<mode>/watermark_results.mat found,
%  the test images are re-embedded with the stored configuration and delta
%  (identical to the main run) and attacked with:
%    - additive brightness offset +/-0.02 (about +/-5 gray levels)
%    - diagonal gain ramp 0.8 -> 1.2 (non-uniform illumination)
%    - vignetting, corner gain 0.7 (radial, quadratic)
%  These attacks are deterministic (no random seeds).
%  Outputs (results_comparison): extra_attacks.csv, extra_attacks.tex,
%  Extra_attacks.png; per run: results_<mode>/extra_attacks.mat
%  The core functions below are copied verbatim from watermark_eval.m (v6).
%% ======================================================================
clc; clear; close all;

modes  = {'baseline','lqim','lqim_mu10','rdm_L10','rdm_L25','rdm_L50','rdm_L100', ...
          'gaininv_wInf','gaininv','gaininv_f0.25','gaininv_f0.50','gaininv_f0.75', ...
          'gaininv_f0.50_w5','gaininv_f0.50_w15','gaininv_w5','gaininv_w15'};
labels = {'Plain QIM','LQIM','LQIM (mu = 10)','RDM (L = 10)','RDM (L = 25)','RDM (L = 50)','RDM (L = 100)', ...
          'Global-mean QIM','LN-QIM','LN-QIM + floor 0.25', ...
          'LN-QIM + floor 0.5','LN-QIM + floor 0.75', ...
          'LN-QIM + floor 0.5, 5x5','LN-QIM + floor 0.5, 15x15','LN-QIM, 5x5','LN-QIM, 15x15'};
figModes = {'baseline','gaininv_wInf','rdm_L25','rdm_L50','gaininv','gaininv_f0.50'};   % drawn in the figure (this order)

outDir = fullfile(pwd,'results_comparison');
if ~exist(outDir,'dir'), mkdir(outDir); end
xatk = extraAttackList();
nX   = size(xatk,1);
done = false(1,numel(modes));
MU   = nan(nX,numel(modes));  SD = MU;  MD = MU;
rows = {};

for i = 1:numel(modes)
    f = fullfile(pwd,['results_' modes{i}],'watermark_results.mat');
    if ~exist(f,'file'), continue; end
    L   = load(f,'config');  cfg = L.config;
    P   = configToP(cfg);
    wmRaw = toRGB(im2double(imread(cfg.wmFile)));
    files = cfg.testFiles;  keys = cfg.testKeys;  delta = cfg.bestDelta;
    ber = nan(nX,numel(files)*numel(keys));  q = 0;
    for k = 1:numel(files)
        H0 = buildHost(fullfile(cfg.dataDir,files{k}),wmRaw,P,keys(1));
        for kk = 1:numel(keys)
            H  = setKey(H0,keys(kk),P);
            Iw = embedStore(H,delta,P);
            q  = q + 1;
            for a = 1:nX
                ber(a,q) = 100*mean(extractQIM(xatk{a,2}(Iw),H,delta,P) ~= H.bits);
            end
        end
    end
    attackNames = xatk(:,1); %#ok<NASGU>
    save(fullfile(pwd,['results_' modes{i}],'extra_attacks.mat'),'ber','attackNames','delta');
    done(i) = true;
    for a = 1:nX
        MU(a,i) = mean(ber(a,:));  SD(a,i) = std(ber(a,:));  MD(a,i) = qtile(ber(a,:),0.5);
        rows(end+1,:) = {labels{i},xatk{a,1},delta,MU(a,i),SD(a,i),MD(a,i),max(ber(a,:))}; %#ok<AGROW>
    end
    fprintf('[extra attacks] %-32s delta = %.2f |',labels{i},delta);
    fprintf(' %6.2f',MU(:,i));  fprintf('\n');
end
if ~any(done), error('No finished run found (results_<mode>/watermark_results.mat).'); end

XT = cell2table(rows,'VariableNames',{'Mode','Attack','Delta','BER_mean_pct','BER_std_pct','BER_median_pct','BER_max_pct'});
writetable(XT,fullfile(outDir,'extra_attacks.csv'));

% console summary (mean BER, %)
fprintf('\n%-34s',''); fprintf('%18s',xatk{:,1}); fprintf('\n');
for i = find(done)
    fprintf('%-34s',labels{i}); fprintf('%18.2f',MU(:,i)); fprintf('\n');
end

% LaTeX rows (mean +/- std) for all finished modes
fid = fopen(fullfile(outDir,'extra_attacks.tex'),'w');
fprintf(fid,'%% Mode'); fprintf(fid,' & %s',xatk{:,1}); fprintf(fid,' \\\\\n');
for i = find(done)
    fprintf(fid,'%s',labels{i});
    for a = 1:nX, fprintf(fid,' & %.2f $\\pm$ %.2f',MU(a,i),SD(a,i)); end
    fprintf(fid,' \\\\\n');
end
fclose(fid);

% grouped bars for the figure modes
[~,iF] = ismember(figModes,modes);  iF = iF(iF > 0);  iF = iF(done(iF));   % keep the figure order
if ~isempty(iF)
    cols = modeStyle(modes);
    h = figure('Name','Extra attacks','NumberTitle','off','Color','w','Position',[60 60 1200 560]);
    hb = bar(MU(:,iF),'grouped');  hold on;  grid on;
    for j = 1:numel(iF)
        hb(j).FaceColor = cols(iF(j),:);  hb(j).EdgeColor = 'w';  hb(j).LineWidth = 0.5;
        try
            x = hb(j).XEndPoints;
        catch
            nF = numel(iF);  gw = min(0.8,nF/(nF+1.5));  x = (1:nX) - gw/2 + (2*j-1)*gw/(2*nF);
        end
        errorbar(x,MU(:,iF(j)),min(SD(:,iF(j)),MU(:,iF(j))),min(SD(:,iF(j)),100-MU(:,iF(j))), ...
            'k.','HandleVisibility','off');
        for a = 1:nX                                  % label only the bars that are too short to see
            if MU(a,iF(j)) < 5
                text(x(a),MU(a,iF(j))+SD(a,iF(j))+1.5,sprintf('%.2f',MU(a,iF(j))),'Rotation',90, ...
                    'FontSize',7,'Color',[0.32 0.32 0.30],'HorizontalAlignment','left','VerticalAlignment','middle');
            end
        end
    end
    plot([0.4 nX+0.6],[50 50],'k--','HandleVisibility','off');
    set(gca,'XTick',1:nX,'XTickLabel',xatk(:,1),'XTickLabelRotation',0);
    xlim([0.4 nX+0.6]);  ylim([0 100]);  ylabel('BER (%)');
    legend(hb,labels(iF),'Location','northoutside','Orientation','horizontal','NumColumns',3,'FontSize',8);
    title('Additional valumetric attacks (mean \pm std over test images \times keys)');
    ax = findall(h,'Type','axes');
    for j = 1:numel(ax), try, ax(j).Toolbar.Visible = 'off'; catch, end, end
    drawnow;
    try, exportgraphics(h,fullfile(outDir,'Extra_attacks.png'),'Resolution',300);
    catch, saveas(h,fullfile(outDir,'Extra_attacks.png')); end
end
fprintf('\nExtra attacks written to %s\n',outDir);

%% ======================================================================
%                          LOCAL FUNCTIONS
%% ======================================================================
function [cols,mk,ls] = modeStyle(modes)
% Fixed color, marker and line style per METHOD (not per position), so a method looks
% the same in every figure. Hues from a validated categorical palette (the methods drawn
% together pass the colour-blind separation check in their plotting order). Variants of
% one method share its hue and differ by marker and line style:
%   blue   = gain-invariant QIM without floor (and its floor-0.25 variant)
%   orange = gain-invariant QIM with floor 0.5, window 9x9 (and its 5x5 / 15x15 / f0.75 variants)
%   aqua   = RDM (L = 25 solid; L = 10 / 50 / 100 other styles where aqua would clash)
    map = { 'baseline',          [0.000 0.514 0.000], 's', '-';    % green
            'lqim',              [0.890 0.286 0.282], 'v', '-';    % red
            'lqim_mu10',         [0.910 0.482 0.643], '^', '-';    % magenta
            'gaininv_wInf',      [0.384 0.314 0.839], 'd', '-';    % violet
            'rdm_L10',           [0.106 0.686 0.478], '<', '--';   % aqua, dashed
            'rdm_L25',           [0.106 0.686 0.478], 'h', '-';    % aqua
            'rdm_L50',           [0.929 0.631 0.000], '>', '-';    % yellow (shown next to L = 25)
            'rdm_L100',          [0.106 0.686 0.478], '*', ':';    % aqua, dotted
            'gaininv',           [0.165 0.471 0.839], 'o', '-';    % blue
            'gaininv_f0.25',     [0.165 0.471 0.839], 'x', '--';   % blue, dashed
            'gaininv_f0.50',     [0.922 0.408 0.204], 'o', '-';    % orange
            'gaininv_f0.75',     [0.922 0.408 0.204], '+', '-.';   % orange, dash-dot
            'gaininv_f0.50_w5',  [0.922 0.408 0.204], '^', '--';   % orange, dashed
            'gaininv_f0.50_w15', [0.922 0.408 0.204], 's', ':';    % orange, dotted
            'gaininv_w5',        [0.165 0.471 0.839], '^', '--';   % blue, dashed
            'gaininv_w15',       [0.165 0.471 0.839], 's', ':' };  % blue, dotted
    cols = repmat([0.48 0.48 0.46],numel(modes),1);
    mk   = repmat({'x'},1,numel(modes));
    ls   = repmat({'-'},1,numel(modes));
    for i = 1:numel(modes)
        j = find(strcmp(map(:,1),modes{i}),1);
        if ~isempty(j), cols(i,:) = map{j,2};  mk{i} = map{j,3};  ls{i} = map{j,4}; end
    end
end

function atk = extraAttackList()
    atk = { ...
        'Offset +0.02',             @(X) min(max(X + 0.02,0),1); ...
        'Offset -0.02',             @(X) min(max(X - 0.02,0),1); ...
        'Gain ramp 0.8-1.2',        @(X) min(max(X.*rampMap(size(X),0.8,1.2),0),1); ...
        'Vignetting (corner 0.7)',  @(X) min(max(X.*vignetteMap(size(X),0.7),0),1)};
end

function G = rampMap(sz,g0,g1)
% Gain growing linearly along the main diagonal: g0 at the top-left, g1 at the bottom-right
% (diagonal, so that neither the row nor the column scan of RDM is favoured)
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    t = ((r-1)/(sz(1)-1) + (c-1)/(sz(2)-1))/2;
    G = g0 + (g1-g0)*t;
end

function G = vignetteMap(sz,gc)
% Radial quadratic fall-off: gain 1 at the centre, gc in the corners
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    u  = (r-(sz(1)+1)/2)/((sz(1)-1)/2);   v = (c-(sz(2)+1)/2)/((sz(2)-1)/2);
    rr = sqrt(u.^2 + v.^2)/sqrt(2);         % 0 at the centre, 1 in the corners
    G  = 1 - (1-gc)*rr.^2;
end

function P = configToP(cfg)
% Rebuild the parameter struct of watermark_eval.m from a saved configuration
    if isfield(cfg,'method'), method = cfg.method;
    elseif cfg.gainInvariant, method = 'gaininv';
    else, method = 'qim';
    end
    P = struct('method',method,'level',cfg.level,'B',cfg.B,'Mmax',cfg.Mmax,'Rplane',cfg.Rplane, ...
        'useDither',cfg.useDither,'gainInvariant',strcmp(method,'gaininv'),'normWin',cfg.normWin, ...
        'mFloorFrac',cfg.mFloorFrac,'fpIter',4,'rdmL',50,'rdmP',2,'lqimMu',NaN,'lqimXs',2^cfg.level);
    flds = {'fpIter','rdmL','rdmP','lqimMu','lqimXs'};
    for j = 1:numel(flds)
        if isfield(cfg,flds{j}), P.(flds{j}) = cfg.(flds{j}); end
    end
end

function I = loadHost(file,P)
% RGB in [0,1], cropped (no interpolation) to a multiple of max(8,2^level)
    I   = toRGB(im2double(imread(file)));
    blk = max(8,2^P.level);
    hh  = blk*floor(size(I,1)/blk);  ww = blk*floor(size(I,2)/blk);
    I   = I(1:hh,1:ww,:);                         % JPEG block alignment kept
end

function H = buildHost(file,wmRaw,P,key)
    I   = loadHost(file,P);
    S   = (size(I,1)/2^P.level)*(size(I,2)/2^P.level);   % slots in the LL sub-band of the luminance
    M   = min(P.Mmax, floor(sqrt(S/(3*sum(P.Rplane)))));
    if M < 4, error('Host image %s is too small.',file); end
    Wref = min(max(imresize(wmRaw,[M M]),0),1);
    bits = bitsFromWM(Wref,P.B);
    H = struct('I',I,'M',M,'S',S,'Wref',Wref,'bits',bits,'file',file);
    H.Wq = wmFromBits(bits,M,P.B);                % quantized reference = what is really embedded
    H = setKey(H,key,P);
end

function H = setKey(H,key,P)
% Key material: slot permutation, whitening sequence, dither
    [H.slotMap,H.pn,H.dith] = makeSlotsUEP(H.S,numel(H.bits),P.B,P.Rplane,key,P.useDither);
    H.bitsEmb = xor(H.bits,H.pn);
    H.key = key;
end

function [Iw,info] = embedStore(H,delta,P)
% Embed, then quantize to 8 bits (what is really stored in a file)
    [Iw,info] = embedQIM(H.I,H.bitsEmb,H.slotMap,H.dith,delta,P);
    Iw = im2double(im2uint8(Iw));
end

function I = toRGB(I)
    if size(I,3)==1, I = repmat(I,1,1,3); end
    if size(I,3)>3,  I = I(:,:,1:3);      end
end

function Y = rgb2lum(I)
    Y = 0.299*I(:,:,1) + 0.587*I(:,:,2) + 0.114*I(:,:,3);
end

function C = llCoeffs(Y,level)
% Orthonormal Haar LL at the given level = 2^level * mean of each 2^level x 2^level
% block (identical to iterating dwt2(.,'haar') on even-sized images)
    s = 2^level;  [h,w] = size(Y);
    C = reshape(sum(sum(reshape(Y,s,h/s,s,w/s),1),3),h/s,w/s)/s;
end

function m = localMean(C,P)
% Local mean of the LL band, floored: always above 1e-3 (no division by zero),
% and optionally above mFloorFrac x mid-gray (limits noise amplification in dark areas)
    mid      = 2^P.level*0.5;                       % LL value of mid-gray
    floorVal = max(1e-3, P.mFloorFrac*mid);
    if isinf(P.normWin)                             % normWin = Inf: one GLOBAL mean (global gain estimate)
        m = max(mean(C(:))*ones(size(C)),floorVal);
    else
        m = max(imfilter(C,ones(P.normWin)/P.normWin^2,'replicate'),floorVal);
    end
    % NOTE: a ceiling on m (to weaken embedding in bright smooth regions) was tested and
    % rejected: above the ceiling the scheme is plain QIM again, so gain/gamma invariance
    % is lost exactly in the bright regions (BER ~50 % under gain +/-10 %).
end

function g = rdmNorm(y,P)
% RDM normalizer computed from received coefficients (column scan of the LL band):
% g(k) = ( mean_{i=1..min(L,k-1)} |y(k-i)|^p )^(1/p), g(1) = mid-gray LL value.
% Same rule as in rdmEmbed, so encoder and decoder agree without iterations.
    y  = y(:);  n = numel(y);  c = 2^P.level*0.5;
    cs = [0; cumsum(abs(y).^P.rdmP)];               % cs(j) = sum of the first j-1 terms
    k  = (1:n)';  a = max(1,k-P.rdmL);  cnt = k - a;
    s  = cs(k) - cs(a);                             % sum over y(a..k-1)
    g  = c*ones(n,1);
    v  = cnt > 0;
    g(v) = (s(v)./cnt(v)).^(1/P.rdmP);
    g  = max(g,1e-3);
end

function y = rdmEmbed(x,bitSlot,dith,delta,P)
% Causal RDM: each slot is quantized after normalization by the l_p norm of the
% L previous WATERMARKED coefficients (Perez-Gonzalez et al., IEEE TSP 2005).
% bitSlot(k) = bit carried by coefficient k, NaN for unused coefficients.
    n = numel(x);  L = P.rdmL;  p = P.rdmP;  c = 2^P.level*0.5;
    y = x(:);  ap = zeros(n,1);  run = 0;
    for k = 1:n
        cnt = min(k-1,L);
        if cnt == 0, g = c; else, g = max((run/cnt)^(1/p),1e-3); end
        if ~isnan(bitSlot(k))
            z    = c*x(k)/g;
            off  = dith(k)*delta + bitSlot(k)*delta/2;
            y(k) = (delta*round((z-off)/delta) + off)*g/c;
        end
        ap(k) = abs(y(k))^p;  run = run + ap(k);
        if k > L, run = run - ap(k-L); end          % window = y(k-L+1..k) for the next step
    end
end

function sb = slotBits(S,b,slotMap)
% Bit carried by every LL coefficient (NaN = coefficient not used)
    sb = nan(S,1);  B = numel(slotMap);  mp = numel(b)/B;
    for p = 1:B
        bp = b((p-1)*mp+1:p*mp);
        for r = 1:size(slotMap{p},2), sb(slotMap{p}(:,r)) = bp; end
    end
end

function s = lqimScale(P)
% Scale of the companded domain chosen so that one step at mid-gray equals delta in the
% LL domain. It only relabels delta (which is selected by the same PSNR rule anyway).
    c = 2^P.level*0.5;
    s = P.lqimXs*(1 + P.lqimMu*c/P.lqimXs)*log1p(P.lqimMu)/P.lqimMu;
end

function u = lqimFwd(x,P)
% mu-law compression of LQIM (Kalantari & Ahadi, IEEE TIP 2010), Xs = largest LL value
    u = lqimScale(P)*log1p(P.lqimMu*abs(x)/P.lqimXs)/log1p(P.lqimMu);
end

function x = lqimInv(u,P)
    x = P.lqimXs/P.lqimMu*expm1(u/lqimScale(P)*log1p(P.lqimMu));
end

function bits = bitsFromWM(W,B)
% Color watermark (M x M x 3, in [0,1]) -> B MSB bit-planes per channel -> column vector
    Wq   = uint8(min(max(round(W*(2^B-1)),0),2^B-1));
    bits = false(size(W,1),size(W,2),3,B);
    for p = 1:B
        bits(:,:,:,p) = logical(bitget(Wq,B-p+1));
    end
    bits = bits(:);
end

function W = wmFromBits(bits,M,B)
    bits = reshape(double(bits),M,M,3,B);
    Wq = zeros(M,M,3);
    for p = 1:B
        Wq = Wq + bits(:,:,:,p)*2^(B-p);
    end
    W = Wq/(2^B-1);
end

function [slotMap,pn,dith] = makeSlotsUEP(S,m,B,Rplane,key,useDither)
% Key-driven slot allocation with UNEQUAL protection per bit-plane,
% whitening sequence pn and per-slot dither in [0,1) (fraction of delta).
    mp = m/B;
    if numel(Rplane) ~= B, error('Rplane must have exactly B = %d entries.',B); end
    need = mp*sum(Rplane);
    if need > S, error('Payload needs %d slots but only %d are available.',need,S); end
    s = rng;  rng(key);
    perm = randperm(S);
    pn   = rand(m,1) > 0.5;
    if useDither, dith = rand(S,1); else, dith = zeros(S,1); end
    rng(s);
    slotMap = cell(1,B);  pos = 0;
    for p = 1:B
        slotMap{p} = reshape(perm(pos+1:pos+mp*Rplane(p)),mp,Rplane(p));
        pos = pos + mp*Rplane(p);
    end
end

function zn = qimSlots(z,b,slotMap,dith,delta)
% Dithered QIM on the selected slots: bit b in slot n -> lattice delta*k + b*delta/2 + dith(n)*delta
    zn = z;
    B  = numel(slotMap);  mp = numel(b)/B;
    for p = 1:B
        bp = b((p-1)*mp+1 : p*mp);
        for r = 1:size(slotMap{p},2)
            idx = slotMap{p}(:,r);
            off = dith(idx)*delta + bp*delta/2;
            zn(idx) = delta*round((z(idx) - off)/delta) + off;
        end
    end
end

function [Iw,info] = embedQIM(I,bits,slotMap,dith,delta,P)
    Y  = rgb2lum(I);
    LL = llCoeffs(Y,P.level);
    x  = LL(:);
    b  = double(bits(:));
    c  = 2^P.level*0.5;                           % mid-gray LL value
    info = struct('m',[],'xn',[],'size',size(LL));
    switch P.method
        case 'qim'
            xn = qimSlots(x,b,slotMap,dith,delta);
        case 'gaininv'
            % z = c * x / localMean(x): a global gain g multiplies x and its local
            % mean alike, so z is unchanged. Fixed-point iterations make the local
            % means of the WATERMARKED band (what the decoder sees) match.
            xn = x;
            for it = 1:P.fpIter
                m  = localMean(reshape(xn,size(LL)),P);  m = m(:);
                xn = qimSlots(x.*c./m,b,slotMap,dith,delta).*m./c;
            end
            info.m = m;                               % local means used for the final quantization
        case 'rdm'
            xn = rdmEmbed(x,slotBits(numel(x),b,slotMap),dith,delta,P);
        case 'lqim'
            xn = lqimInv(qimSlots(lqimFwd(x,P),b,slotMap,dith,delta),P);
        otherwise
            error('Unknown method "%s".',P.method);
    end
    info.xn = xn;
    s  = 2^P.level;
    dY = kron(reshape(xn - x,size(LL)),ones(s))/s;   % exact inverse Haar of an LL-only change
    Iw = I + repmat(dY,1,1,3);                       % same luminance offset on R,G,B
    Iw = min(max(Iw,0),1);
end

function z = toQDomain(LL,P)
% Received LL band -> domain in which the QIM lattices are defined
    c = 2^P.level*0.5;
    switch P.method
        case 'gaininv'
            m = localMean(LL,P);  z = c*LL(:)./m(:);
        case 'rdm'
            x = LL(:);  z = c*x./rdmNorm(x,P);
        case 'lqim'
            z = lqimFwd(LL(:),P);
        otherwise
            z = LL(:);
    end
end

function [bits,We] = extractQIM(Iatt,H,delta,P)
% BLIND extraction: soft-decision averaging over the copies of each bit-plane
    Iatt = fitSize(toRGB(Iatt),size(H.I,1),size(H.I,2));
    LL = llCoeffs(rgb2lum(Iatt),P.level);
    x  = toQDomain(LL,P);
    mp = H.M*H.M*3;
    bitsv = false(mp*P.B,1);
    for p = 1:P.B
        soft = zeros(mp,1);
        for r = 1:size(H.slotMap{p},2)
            idx = H.slotMap{p}(:,r);
            xs  = x(idx) - H.dith(idx)*delta;
            q0  = delta*round(xs/delta);
            q1  = delta*round((xs - delta/2)/delta) + delta/2;
            soft = soft + (abs(xs-q0) - abs(xs-q1));  % > 0 -> closer to the bit-1 lattice
        end
        bitsv((p-1)*mp+1 : p*mp) = soft > 0;
    end
    bits = xor(bitsv,H.pn);
    We   = wmFromBits(bits,H.M,P.B);
end

function A = fitSize(A,h,w)
% Bring an attacked image back to the host size, anchored at the top-left corner
% (crop if larger, zero-pad if smaller). No re-synchronization is attempted.
    A = A(1:min(end,h),1:min(end,w),:);
    if size(A,1) < h || size(A,2) < w
        A(h,w,end) = 0;
    end
end

function q = qtile(v,p)
% Quantile with linear interpolation, NaNs ignored (no Statistics Toolbox needed)
    v = sort(v(~isnan(v)));
    if isempty(v), q = NaN; return; end
    pos = 1 + (numel(v)-1)*p;
    lo = floor(pos);  hi = ceil(pos);
    q = v(lo) + (pos-lo)*(v(hi)-v(lo));
end
