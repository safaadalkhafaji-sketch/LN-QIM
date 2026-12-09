%% ======================================================================
%  Compare several runs of watermark_eval.m (v6)
%  Reads results_<mode>/watermark_results.mat and writes, in results_comparison:
%    - comparison_table.csv / .tex : BER mean / std / median per attack and mode
%    - comparison_psnr.csv         : imperceptibility, delta, timing per mode
%    - comparison_by_subset.csv    : BER per host resolution
%    - Comparison_BER.png          : grouped bars, two panels
%    - Valumetric_sweep_comparison.png / valumetric_sweep_comparison.csv
%    - Operating_curves.png / operating_points.csv / equal_quality_BER.csv
%    - Fixed_point_study.png / fixed_point_study.csv (gain-invariant runs)
%  Runs that are missing are skipped; runs made with v5 simply lack the new parts.
%% ======================================================================
clc; clear; close all;

modes  = {'baseline','lqim','lqim_mu10','rdm_L10','rdm_L25','rdm_L50','rdm_L100', ...
          'gaininv_wInf','gaininv','gaininv_f0.25','gaininv_f0.50','gaininv_f0.75', ...
          'gaininv_f0.50_w5','gaininv_f0.50_w15','gaininv_w5','gaininv_w15'};
labels = {'Plain QIM','LQIM','LQIM (\mu = 10)','RDM (L = 10)','RDM (L = 25)','RDM (L = 50)','RDM (L = 100)', ...
          'Global-mean QIM','LN-QIM','LN-QIM + floor 0.25','LN-QIM + floor 0.5','LN-QIM + floor 0.75', ...
          'LN-QIM + floor 0.5, 5x5','LN-QIM + floor 0.5, 15x15','LN-QIM, 5x5','LN-QIM, 15x15'};
% modes shown in the LaTeX table and in the bar figure (all modes go to the CSV files)
tableModes = {'baseline','rdm_L25','rdm_L50','gaininv','gaininv_f0.50'};
% modes drawn in the sweep / operating-curve figures (all modes go to the CSV files)
curveModes = {'baseline','lqim','rdm_L25','rdm_L50','gaininv','gaininv_f0.50'};
% families of the trade-off (frontier) figure
famRDM  = {'rdm_L10','rdm_L25','rdm_L50','rdm_L100'};                famRDMlab = {'L=10','L=25','L=50','L=100'};
famGI   = {'gaininv_w5','gaininv','gaininv_w15'};                    famGIlab  = {'5x5','9x9','15x15'};   % proposed (no floor)
famGF   = {'gaininv_f0.50_w5','gaininv_f0.50','gaininv_f0.50_w15'};   famGFlab  = {'5x5','9x9','15x15'};   % + floor 0.5
% equal-quality comparison: BER interpolated at these PSNR values (dB)
eqGlobalPSNR = 38;                     % global PSNR
eqLocalPSNR  = 36;                     % worst 64x64 block PSNR

keep   = cellfun(@(m) exist(fullfile(pwd,['results_' m],'watermark_results.mat'),'file')==2, modes);
if ~all(keep)
    fprintf('Skipping runs not found: %s\n',strjoin(modes(~keep),', '));
end
modes = modes(keep);  labels = labels(keep);
if numel(modes) < 2, error('Need at least two finished runs to compare.'); end
outDir = fullfile(pwd,'results_comparison');
if ~exist(outDir,'dir'), mkdir(outDir); end
paperDir = fullfile(outDir,'figs');                 % vector PDFs for the paper (no titles, 8-pt text)
if ~exist(paperDir,'dir'), mkdir(paperDir); end

nM = numel(modes);
R  = cell(1,nM);
for i = 1:nM
    R{i} = load(fullfile(pwd,['results_' modes{i}],'watermark_results.mat'));
    for fld = {'VS','OC','CV'}
        if ~isfield(R{i},fld{1}), R{i}.(fld{1}) = []; end      % runs made before v6
    end
end
[cols,mk,ls] = modeStyle(modes);       % one fixed color, marker and line style per method, identical in every figure

% The comparison is only meaningful on the same images, keys and watermark
for i = 2:nM
    if ~isequal(sort(R{i}.config.testFiles),sort(R{1}.config.testFiles)) || ...
       ~isequal(R{i}.config.testKeys,R{1}.config.testKeys)
        warning('Run "%s" was not made on the same test images / keys as "%s".',modes{i},modes{1});
    end
    if ~strcmp(R{i}.config.wmFile,R{1}.config.wmFile)
        warning('Run "%s" used a different watermark file than "%s".',modes{i},modes{1});
    end
end

attacks = R{1}.S.Attack;
nAtk = numel(attacks);
mu = zeros(nAtk,nM);  sd = zeros(nAtk,nM);  md = zeros(nAtk,nM);
for i = 1:nM
    [tf,loc] = ismember(attacks,R{i}.S.Attack);
    if ~all(tf), error('Attack lists differ between runs.'); end
    mu(:,i) = R{i}.S.mean_BER_pct(loc);
    sd(:,i) = R{i}.S.std_BER_pct(loc);
    md(:,i) = R{i}.S.median_BER_pct(loc);
end
sd(isnan(sd)) = 0;

%% ---- Tables ----
C = table(attacks,'VariableNames',{'Attack'});
for i = 1:nM
    tag = matlab.lang.makeValidName(modes{i});
    C.(['BERmean_' tag])   = mu(:,i);
    C.(['BERstd_' tag])    = sd(:,i);
    C.(['BERmedian_' tag]) = md(:,i);
end
writetable(C,fullfile(outDir,'comparison_table.csv'));

z = zeros(nM,1);
Pt = table(labels(:),z,z,z,z,z,z,z,z,z, ...
    'VariableNames',{'Mode','Delta','PSNR_mean','PSNR_std','PSNR_min','PSNR_localMin_mean', ...
                     'PSNR_localMin_min','SSIM_mean','SSIM_min','tEmbed_s'});
for i = 1:nM
    E = R{i}.E;
    Pt.Delta(i)     = R{i}.config.bestDelta;
    Pt.PSNR_mean(i) = mean(E.PSNR);   Pt.PSNR_std(i) = std(E.PSNR);   Pt.PSNR_min(i) = min(E.PSNR);
    if ismember('PSNR_localMin',E.Properties.VariableNames)
        Pt.PSNR_localMin_mean(i) = mean(E.PSNR_localMin);  Pt.PSNR_localMin_min(i) = min(E.PSNR_localMin);
    else
        Pt.PSNR_localMin_mean(i) = NaN;  Pt.PSNR_localMin_min(i) = NaN;
    end
    Pt.SSIM_mean(i) = mean(E.SSIM_Y); Pt.SSIM_min(i) = min(E.SSIM_Y);  Pt.tEmbed_s(i) = mean(E.tEmbed_s);
end
writetable(Pt,fullfile(outDir,'comparison_psnr.csv'));

fprintf('===== Imperceptibility =====\n');  disp(Pt);
fprintf('===== BER (%%), mean +/- std [median] =====\n');
fprintf('%-34s',''); fprintf('%32s',labels{:}); fprintf('\n');
for a = 1:nAtk
    fprintf('%-34s',attacks{a});
    for i = 1:nM, fprintf('%13.2f +/- %5.2f [%5.2f]',mu(a,i),sd(a,i),md(a,i)); end
    fprintf('\n');
end

% LaTeX table (subset of modes): best (lowest) mean per attack in bold
iT = find(ismember(modes,tableModes));
if numel(iT) < 2, iT = 1:nM; end
nT = numel(iT);
fid = fopen(fullfile(outDir,'comparison_table.tex'),'w');
fprintf(fid,'\\begin{table*}[t]\n\\centering\n');
fprintf(fid,['\\caption{BER (\\%%), mean $\\pm$ std over test images $\\times$ keys. Bold: best mode when the ' ...
             'difference exceeds 0.1 point and the best BER is below 20\\%%.}\n']);
fprintf(fid,'\\label{tab:comparison}\n\\small\n');
fprintf(fid,'\\begin{tabular}{l%s}\n\\hline\n',repmat('c',1,nT));
fprintf(fid,'Attack'); fprintf(fid,' & %s',labels{iT}); fprintf(fid,' \\\\\n\\hline\n');
for a = 1:nAtk
    fprintf(fid,'%s',strrep(strrep(attacks{a},'%','\%'),'&','\&'));
    mT = mu(a,iT);
    [~,ibest] = min(mT);
    for j = 1:nT
        i = iT(j);
        s = sprintf('%.2f $\\pm$ %.2f',mu(a,i),sd(a,i));
        if j == ibest && max(mT) - min(mT) > 0.1 && mT(j) < 20
            s = ['\textbf{' s '}'];
        end
        fprintf(fid,' & %s',s);
    end
    fprintf(fid,' \\\\\n');
end
fprintf(fid,'\\hline\n');
fprintf(fid,'$\\Delta$'); for i = iT, fprintf(fid,' & %.2f',Pt.Delta(i)); end
fprintf(fid,' \\\\\n');
fprintf(fid,'PSNR (dB)'); for i = iT, fprintf(fid,' & %.2f $\\pm$ %.2f',Pt.PSNR_mean(i),Pt.PSNR_std(i)); end
fprintf(fid,' \\\\\n');
fprintf(fid,'Min. PSNR (dB)'); for i = iT, fprintf(fid,' & %.2f',Pt.PSNR_min(i)); end
fprintf(fid,' \\\\\n');
fprintf(fid,'Worst %dx%d block PSNR (dB)',64,64); for i = iT, fprintf(fid,' & %.2f',Pt.PSNR_localMin_mean(i)); end
fprintf(fid,' \\\\\n');
fprintf(fid,'SSIM$_Y$'); for i = iT, fprintf(fid,' & %.4f',Pt.SSIM_mean(i)); end
fprintf(fid,' \\\\\n\\hline\n\\end{tabular}\n\\end{table*}\n');
fclose(fid);

%% ---- Per-subset comparison (host resolution) ----
hasSub = all(cellfun(@(x) ismember('Subset',x.T.Properties.VariableNames),R));
if hasSub
    subsets = unique(R{1}.E.Subset,'stable');
    rows = {};
    fprintf('\n===== Per subset =====\n');
    for s = 1:numel(subsets)
        for i = 1:nM
            e = R{i}.E(strcmp(R{i}.E.Subset,subsets{s}),:);
            fprintf('%-10s %-30s PSNR = %.2f +/- %.2f dB (min %.2f)\n',subsets{s},labels{i}, ...
                mean(e.PSNR),std(e.PSNR),min(e.PSNR));
        end
        for a = 1:nAtk
            vals = cell(1,nM);
            for i = 1:nM
                t = R{i}.T(strcmp(R{i}.T.Subset,subsets{s}) & strcmp(R{i}.T.Attack,attacks{a}),:);
                vals{i} = mean(t.BER_pct,'omitnan');
            end
            rows(end+1,:) = [subsets(s), attacks(a), vals]; %#ok<AGROW>
        end
    end
    CS = cell2table(rows,'VariableNames',[{'Subset','Attack'}, ...
        cellfun(@(m) ['BERmean_' matlab.lang.makeValidName(m)],modes,'UniformOutput',false)]);
    writetable(CS,fullfile(outDir,'comparison_by_subset.csv'));
end

%% ---- Grouped bar figure (table modes): two panels ----
legTxt = arrayfun(@(i) sprintf('%s (\\Delta = %.2f, PSNR = %.2f dB)',labels{i},Pt.Delta(i),Pt.PSNR_mean(i)), ...
    iT,'UniformOutput',false);
muT = mu(:,iT);  sdT = sd(:,iT);
inA = all(muT < 15,2);
groups = {find(inA), find(~inA)};
ttls   = {'(a) Attacks survived by all methods','(b) Valumetric and geometric attacks'};
h = figure('Name','Comparison','NumberTitle','off','Color','w','Position',[60 60 1400 980]);
for g = 1:2
    idx = groups{g};
    if isempty(idx), continue; end
    subplot(2,1,g);
    m = muT(idx,:);  s = sdT(idx,:);
    if numel(idx) == 1
        hb = bar([m; nan(1,nT)],'grouped');               % keep groups when only one attack
    else
        hb = bar(m,'grouped');
    end
    hold on;  grid on;
    for j = 1:nT
        hb(j).FaceColor = cols(iT(j),:);  hb(j).EdgeColor = 'w';  hb(j).LineWidth = 0.5;
        try
            x = hb(j).XEndPoints;  x = x(1:numel(idx));       % R2019b+
        catch
            gw = min(0.8, nT/(nT+1.5));
            x  = (1:numel(idx)) - gw/2 + (2*j-1)*gw/(2*nT);
        end
        errorbar(x,m(:,j),min(s(:,j),m(:,j)),min(s(:,j),100-m(:,j)),'k.','LineWidth',0.8,'HandleVisibility','off');
    end
    set(gca,'XTick',1:numel(idx),'XTickLabel',attacks(idx),'XTickLabelRotation',30,'FontSize',10);
    if g == 1
        ylim([0 max(2,ceil(max(m(:)+s(:))))]);
    else
        ylim([0 100]);
        plot([0.4 numel(idx)+0.6],[50 50],'k--','HandleVisibility','off');   % random guess (caption)
    end
    xlim([0.4 numel(idx)+0.6]);
    ylabel('BER (%)');  title(ttls{g});
    if g == 1, legend(hb(1:nT),legTxt,'Location','northoutside','Orientation','horizontal','NumColumns',3,'FontSize',8); end
end
try, sgtitle('BER under attacks: mean \pm std over test images \times keys'); catch, end
saveFigC(h,fullfile(outDir,'Comparison_BER.png'));
paperBars(muT,sdT,groups,attacks,labels(iT),cols(iT,:),fullfile(paperDir,'comparison_ber.pdf'));

%% ---- Valumetric sweeps (v6) ----
iV = find(cellfun(@(x) ~isempty(x.VS),R) & ismember(modes,curveModes));
if ~isempty(iV)
    hV = figure('Name','Valumetric sweeps','NumberTitle','off','Color','w','Position',[60 60 1450 430]);
    sw = {'berGain','gain','Gain g'; 'berGamma','gamma','\gamma'; 'berGainJPEG','gain',''};
    rowsV = {};
    for s = 1:3
        subplot(1,3,s); hold on; grid on;
        for i = iV
            V = R{i}.VS;
            if s == 3, sw{3,3} = sprintf('Gain g, then JPEG Q=%d',V.compQ); end
            xv = V.(sw{s,2});  yv = mean(V.(sw{s,1}),2);
            plot(xv,yv,[ls{i} mk{i}],'LineWidth',1.4,'MarkerSize',5,'Color',cols(i,:),'MarkerFaceColor',cols(i,:),'DisplayName',labels{i});
            for j = 1:numel(xv)
                rowsV(end+1,:) = {labels{i},sw{s,1},xv(j),yv(j),std(V.(sw{s,1})(j,:))}; %#ok<AGROW>
            end
        end
        plot(xlim,[50 50],'k--','HandleVisibility','off');
        xlabel(sw{s,3}); ylabel('BER (%)'); ylim([0 100]);
        if s == 1, legend('Location','north'); end
    end
    try, sgtitle('Valumetric sweeps on the test set (mean over test images \times keys)'); catch, end
    saveFigC(hV,fullfile(outDir,'Valumetric_sweep_comparison.png'));
    paperSweeps(R(iV),labels(iV),cols(iV,:),mk(iV),ls(iV),fullfile(paperDir,'sweeps.pdf'));
    writetable(cell2table(rowsV,'VariableNames',{'Mode','Sweep','Factor','BER_mean_pct','BER_std_pct'}), ...
        fullfile(outDir,'valumetric_sweep_comparison.csv'));
end

%% ---- Operating curves and equal-quality comparison (v6) ----
iO = find(cellfun(@(x) ~isempty(x.OC),R));           % all modes go to the CSV files
if ~isempty(iO)
    atkO = R{iO(1)}.OC.attacks;
    for i = iO, atkO = intersect(atkO,R{i}.OC.attacks,'stable'); end
    nOA  = numel(atkO);
    hO = figure('Name','Operating curves','NumberTitle','off','Color','w','Position',[40 40 300*nOA+100 640]);
    rowsP = {};  rowsQ = {};
    EQL = nan(nOA,nM);                   % BER at equal worst-block PSNR [attack x mode]
    for a = 1:nOA
        for row = 1:2
            subplot(2,nOA,(row-1)*nOA + a); hold on; grid on;
            for i = iO
                O  = R{i}.OC;
                ja = find(strcmp(O.attacks,atkO{a}),1);
                ber = squeeze(mean(O.BER(:,ja,:),3,'omitnan'));
                if row == 1, px = mean(O.psnr,2); else, px = mean(O.localMin,2); end
                drawIt = ismember(modes{i},curveModes);       % only these are drawn
                if drawIt
                    plot(px,ber,[ls{i} mk{i}],'LineWidth',1.3,'MarkerSize',4,'Color',cols(i,:),'DisplayName',labels{i});
                end
                ib = find(abs(O.deltas - O.bestDelta) < 1e-9,1);
                if ~isempty(ib) && drawIt
                    plot(px(ib),ber(ib),'p','MarkerSize',11,'MarkerFaceColor',cols(i,:), ...
                        'MarkerEdgeColor','k','HandleVisibility','off');
                end
                if row == 1
                    for d = 1:numel(O.deltas)
                        rowsP(end+1,:) = {labels{i},atkO{a},O.deltas(d),mean(O.psnr(d,:)), ...
                            mean(O.localMin(d,:)),ber(d)}; %#ok<AGROW>
                    end
                    rowsQ(end+1,:) = {labels{i},atkO{a}, ...
                        interpAt(mean(O.psnr,2),ber,eqGlobalPSNR), ...
                        interpAt(mean(O.localMin,2),ber,eqLocalPSNR)}; %#ok<AGROW>
                    EQL(a,i) = rowsQ{end,4};
                end
            end
            if row == 1
                xlabel('Global PSNR (dB)');  title(atkO{a},'FontSize',9);
                plot([eqGlobalPSNR eqGlobalPSNR],ylim,'k:','HandleVisibility','off');
            else
                xlabel('Worst 64\times64 block PSNR (dB)');
                plot([eqLocalPSNR eqLocalPSNR],ylim,'k:','HandleVisibility','off');
            end
            ylabel('BER (%)');
            if a == 1 && row == 1, legend('Location','northwest','FontSize',7); end
        end
    end
    try, sgtitle('BER vs imperceptibility for every \Delta of the grid (star = selected \Delta)'); catch, end
    saveFigC(hO,fullfile(outDir,'Operating_curves.png'));
    writetable(cell2table(rowsP,'VariableNames',{'Mode','Attack','Delta','PSNR','PSNR_localMin','BER_pct'}), ...
        fullfile(outDir,'operating_points.csv'));
    QT = cell2table(rowsQ,'VariableNames',{'Mode','Attack', ...
        sprintf('BER_at_PSNR_%gdB',eqGlobalPSNR),sprintf('BER_at_worstBlock_%gdB',eqLocalPSNR)});
    writetable(QT,fullfile(outDir,'equal_quality_BER.csv'));
    fprintf('\n===== BER (%%) at equal quality (interpolated over delta; NaN = target outside the grid) =====\n');
    disp(QT);

    % Frontier at EQUAL LOCAL IMPERCEPTIBILITY (worst 64x64 block = eqLocalPSNR): the fair
    % version of the trade-off figure, since methods differ by up to 3.3 dB in worst-block PSNR
    jX = find(strcmp(atkO,'JPEG Q=30'),1);  jG = find(strcmp(atkO,'Gamma 0.9'),1);
    jB = find(strcmp(atkO,'Gaussian blur 5x5 (sigma 1)'),1);
    if ~isempty(jX) && ~isempty(jG) && ~isempty(jB)
        hE = figure('Name','Frontier at equal local PSNR','NumberTitle','off','Color','w','Position',[60 60 1250 470]);
        xs = [jX jB];  xn = {'JPEG Q=30','Gaussian blur 5x5'};
        for p = 1:2
            subplot(1,2,p); hold on; grid on; set(gca,'YScale','log');
            plotFamily(modes,EQL,xs(p),jG,famRDM,famRDMlab,'-s',modeStyle({'rdm_L25'}),'RDM, causal 1-D window');
            plotFamily(modes,EQL,xs(p),jG,famGI,famGIlab,'-o',modeStyle({'gaininv'}),'LN-QIM, symmetric 2-D window');
            plotFamily(modes,EQL,xs(p),jG,famGF,famGFlab,'--o',modeStyle({'gaininv_f0.50'}),'LN-QIM + floor 0.5');
            for i = find(~ismember(modes,[famRDM famGI famGF]))
                if ~isnan(EQL(xs(p),i)) && ~isnan(EQL(jG,i))
                    plot(EQL(xs(p),i),EQL(jG,i),mk{i},'MarkerSize',8,'MarkerFaceColor',cols(i,:), ...
                        'MarkerEdgeColor','k','Color',cols(i,:),'DisplayName',labels{i});
                end
            end
            xlabel(sprintf('BER under %s (%%)',xn{p}));  ylabel('BER under Gamma 0.9 (%, log scale)');
            ylim([0.5 100]);                 % 5x5 without floor reaches gamma BER < 1 %
            if p == 1, legend('Location','northoutside','Orientation','horizontal','NumColumns',3,'FontSize',7); end
            title(sprintf('(%c) Gamma 0.9 vs %s',char('a'+p-1),xn{p}));
        end
        try, sgtitle(sprintf('Robustness trade-off at equal local imperceptibility (worst 64x64 block = %g dB)',eqLocalPSNR)); catch, end
        saveFigC(hE,fullfile(outDir,'Tradeoff_frontier_equal_local.png'));
        paperFrontier(modes,EQL,[jX jB],jG,{famRDM,famGI,famGF},{famRDMlab,famGIlab,famGFlab}, ...
            {'rdm_L25','gaininv','gaininv_f0.50'},{'RDM, causal window (L)','LN-QIM (N \times N)','LN-QIM + floor 0.5 (N \times N)'}, ...
            {'baseline','lqim','lqim_mu10'},labels,cols,mk,fullfile(paperDir,'frontier_equal_local.pdf'));
    end
end

%% ---- Trade-off frontier: nonlinear valumetric vs compression (v6) ----
% One point per run: x = mean BER under JPEG Q=30, y = mean BER under gamma 0.9 / contrast
% stretch. RDM is drawn as a family over L, the proposed scheme as a family over the window.
aX = find(strcmp(attacks,'JPEG Q=30'),1);
aY = [find(strcmp(attacks,'Gamma 0.9'),1), find(strcmp(attacks,'Contrast stretch'),1)];
if ~isempty(aX) && numel(aY) == 2
    hF = figure('Name','Trade-off frontier','NumberTitle','off','Color','w','Position',[60 60 1250 470]);
    yNames = {'Gamma 0.9','Contrast stretch'};
    for p = 1:2
        subplot(1,2,p); hold on; grid on; set(gca,'YScale','log');
        plotFamily(modes,mu,aX,aY(p),famRDM,famRDMlab,'-s',modeStyle({'rdm_L25'}),'RDM, causal 1-D window');
        plotFamily(modes,mu,aX,aY(p),famGI,famGIlab,'-o',modeStyle({'gaininv'}),'LN-QIM, symmetric 2-D window');
        plotFamily(modes,mu,aX,aY(p),famGF,famGFlab,'--o',modeStyle({'gaininv_f0.50'}),'LN-QIM + floor 0.5');
        others = setdiff(modes,[famRDM famGI famGF],'stable');
        for i = find(ismember(modes,others))
            plot(mu(aX,i),mu(aY(p),i),mk{i},'MarkerSize',8,'MarkerFaceColor',cols(i,:), ...
                'MarkerEdgeColor','k','DisplayName',labels{i});
        end
        xlabel('BER under JPEG Q=30 (%)');  ylabel(sprintf('BER under %s (%%, log scale)',yNames{p}));
        ylim([0.5 100]);                     % 5x5 without floor reaches gamma BER < 1 %
        if p == 1, legend('Location','northoutside','Orientation','horizontal','NumColumns',3,'FontSize',7); end
        title(sprintf('(%c) %s vs JPEG Q=30',char('a'+p-1),yNames{p}));
    end
    try, sgtitle('Robustness trade-off at the 38 dB operating point (mean over test images \times keys)'); catch, end
    saveFigC(hF,fullfile(outDir,'Tradeoff_frontier.png'));
    FT = table(labels(:),Pt.Delta,Pt.PSNR_mean,Pt.PSNR_localMin_mean,mu(aX,:)',mu(aY(1),:)',mu(aY(2),:)', ...
        'VariableNames',{'Mode','Delta','PSNR','PSNR_localMin','BER_JPEG30','BER_Gamma09','BER_ContrastStretch'});
    writetable(FT,fullfile(outDir,'tradeoff_frontier.csv'));
    fprintf('\n===== Trade-off frontier =====\n');  disp(FT);
end

%% ---- Fixed-point study (gain-invariant runs, v6) ----
iC = find(cellfun(@(x) ~isempty(x.CV),R));
if ~isempty(iC)
    hC = figure('Name','Fixed point','NumberTitle','off','Color','w','Position',[60 60 1050 400]);
    rowsC = {};
    for i = iC
        CVi = R{i}.CV;  it = CVi.iters(:);
        subplot(1,2,1);
        semilogy(it,mean(CVi.marginP99,2),[ls{i} mk{i}],'LineWidth',1.4,'Color',cols(i,:),'DisplayName',labels{i}); hold on;
        subplot(1,2,2);
        plot(it,mean(CVi.berJ30,2),[ls{i} mk{i}],'LineWidth',1.4,'Color',cols(i,:),'DisplayName',labels{i}); hold on;
        for t = 1:numel(it)
            rowsC(end+1,:) = {labels{i},it(t),mean(CVi.relAlgMed(t,:)),mean(CVi.relAlgP99(t,:)), ...
                mean(CVi.relStoMed(t,:)),mean(CVi.relStoP99(t,:)),mean(CVi.marginP99(t,:)), ...
                mean(CVi.berNone(t,:)),mean(CVi.berJ50(t,:)),mean(CVi.berJ30(t,:)),mean(CVi.psnr(t,:))}; %#ok<AGROW>
        end
    end
    subplot(1,2,1); grid on; xlabel('Encoder iterations');
    ylabel('99th pct of |\Delta z| / (\Delta/4)'); legend('Location','northeast');
    title('Encoder/decoder mismatch (stored 8-bit image)');
    subplot(1,2,2); grid on; xlabel('Encoder iterations'); ylabel('BER under JPEG Q=30 (%)');
    saveFigC(hC,fullfile(outDir,'Fixed_point_study.png'));
    writetable(cell2table(rowsC,'VariableNames',{'Mode','Iterations','RelMismatch_alg_median', ...
        'RelMismatch_alg_p99','RelMismatch_stored_median','RelMismatch_stored_p99','MarginUsed_p99', ...
        'BER_none_pct','BER_JPEG50_pct','BER_JPEG30_pct','PSNR'}),fullfile(outDir,'fixed_point_study.csv'));
end
fprintf('\nComparison written to %s\n',outDir);

%% ---------------------------- helpers ----------------------------------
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

function plotFamily(modes,mu,aX,aY,fam,famLab,style,col,name)
% Connect the runs of one family (present ones only) and label each point
    [tf,loc] = ismember(fam,modes);
    loc = loc(tf);  lab = famLab(tf);
    if isempty(loc), return; end
    plot(mu(aX,loc),mu(aY,loc),style,'Color',col,'LineWidth',1.6,'MarkerSize',7, ...
        'MarkerFaceColor',col,'DisplayName',name);
    for j = 1:numel(loc)
        text(mu(aX,loc(j)),mu(aY,loc(j)),['  ' lab{j}],'FontSize',8,'Color',col,'VerticalAlignment','bottom');
    end
end

function y0 = interpAt(x,y,x0)
% Linear interpolation of y at x0 along a curve sampled at x (monotonic in delta);
% NaN when x0 lies outside the sampled range
    x = x(:);  y = y(:);  ok = ~isnan(x) & ~isnan(y);
    x = x(ok);  y = y(ok);
    [x,o] = sort(x);  y = y(o);
    [x,u] = unique(x);  y = y(u);
    if numel(x) < 2 || x0 < x(1) || x0 > x(end), y0 = NaN; return; end
    y0 = interp1(x,y,x0,'linear');
end

function exportPaper(h,fname,wCm,hCm)
% Copy of a figure for the paper: no overall title, 8-pt text, fixed size in cm, vector PDF.
% Panel titles (a), (b) are kept; the caption in LaTeX carries the rest.
    g = copyobj(h,groot);  set(g,'Visible','off');
    delete(findall(g,'Type','subplottext'));             % sgtitle (R2018b+)
    set(findall(g,'-property','FontSize'),'FontSize',8);
    set(findall(g,'Type','axes'),'TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1);
    set(g,'Units','centimeters','Position',[2 2 wCm hCm],'PaperUnits','centimeters', ...
        'PaperSize',[wCm hCm],'PaperPosition',[0 0 wCm hCm]);
    drawnow;
    try
        exportgraphics(g,fname,'ContentType','vector');
    catch
        print(g,fname,'-dpdf','-painters');
    end
    close(g);
end

function saveFigC(h,fname)
    ax = findall(h,'Type','axes');
    for i = 1:numel(ax), try, ax(i).Toolbar.Visible = 'off'; catch, end, end
    drawnow;
    try
        exportgraphics(h,fname,'Resolution',300);
    catch
        saveas(h,fname);
    end
end

%% ------------------------- figures for the paper --------------------------
% Built separately from the screen figures: fixed size in cm, 8-pt text, no overall
% title, one shared legend below the panels, vector PDF (tiledlayout: R2020b+).

function paperBars(muT,sdT,groups,attacks,labs,cols,fname)
    f = paperFig(18,15);
    t = tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
    ttl = {'(a) Attacks survived by all methods','(b) Intensity and geometric attacks'};
    nT = size(muT,2);
    for g = 1:2
        idx = groups{g};  if isempty(idx), continue; end
        ax = nexttile(t);  hold(ax,'on');  grid(ax,'on');  box(ax,'on');
        m = muT(idx,:);  sdv = sdT(idx,:);
        if numel(idx) == 1, hb = bar(ax,[m; nan(1,nT)],'grouped'); else, hb = bar(ax,m,'grouped'); end
        for j = 1:nT
            hb(j).FaceColor = cols(j,:);  hb(j).EdgeColor = 'w';  hb(j).LineWidth = 0.3;
            x = hb(j).XEndPoints;  x = x(1:numel(idx));
            errorbar(ax,x,m(:,j),min(sdv(:,j),m(:,j)),min(sdv(:,j),100-m(:,j)),'k.', ...
                'LineWidth',0.5,'CapSize',2,'MarkerSize',1,'HandleVisibility','off');
        end
        lab = strrep(strrep(attacks(idx),'Gaussian ',''),' (rescaled to orig.)','');
        set(ax,'XTick',1:numel(idx),'XTickLabel',lab,'XTickLabelRotation',35,'FontSize',8, ...
            'TickLength',[0.005 0.005]);
        xlim(ax,[0.4 numel(idx)+0.6]);  ylabel(ax,'BER (%)');
        if g == 1
            ylim(ax,[0 max(2,ceil(max(m(:)+sdv(:))))]);
        else
            ylim(ax,[0 100]);  plot(ax,[0.4 numel(idx)+0.6],[50 50],'k--','HandleVisibility','off');
        end
        title(ax,ttl{g},'FontSize',8,'FontWeight','normal');
        if g == 1, lg = legend(ax,hb(1:nT),labs,'NumColumns',nT,'FontSize',8,'Box','off'); end
    end
    lg.Layout.Tile = 'south';
    savePaper(f,fname);
end

function paperSweeps(Rv,labs,cols,mk,ls,fname)
    f = paperFig(18,7);
    t = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    sw = {'berGain','gain','Gain g'; 'berGamma','gamma','\gamma'; 'berGainJPEG','gain','Gain g, then JPEG Q=70'};
    for s = 1:3
        ax = nexttile(t);  hold(ax,'on');  grid(ax,'on');  box(ax,'on');  hl = gobjects(0);
        for i = 1:numel(Rv)
            V = Rv{i}.VS;
            hl(end+1) = plot(ax,V.(sw{s,2}),mean(V.(sw{s,1}),2),[ls{i} mk{i}],'Color',cols(i,:), ...
                'LineWidth',1,'MarkerSize',3,'MarkerFaceColor',cols(i,:)); %#ok<AGROW>
        end
        plot(ax,xlim(ax),[50 50],'k--','HandleVisibility','off');
        ylim(ax,[0 100]);  xlabel(ax,sw{s,3});  ylabel(ax,'BER (%)');
        title(ax,sprintf('(%c)',char('a'+s-1)),'FontSize',8,'FontWeight','normal');
        set(ax,'FontSize',8);
        if s == 1, lg = legend(ax,hl,labs,'NumColumns',numel(Rv),'FontSize',8,'Box','off'); end
    end
    lg.Layout.Tile = 'south';
    savePaper(f,fname);
end

function paperFrontier(modes,EQL,xs,jG,fams,famLabs,famKeys,famNames,single,labels,cols,mk,fname)
% Families drawn as lines; point labels placed on alternating sides to avoid overlap.
    f = paperFig(18,8.5);
    t = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    xn = {'BER under JPEG Q=30 (%)','BER under Gaussian blur 5x5 (%)'};
    style = {'-s','-o','--o'};
    side  = {'center','right','left'};       % RDM above, LN-QIM below-left, floor above-right
    va    = {'bottom','top','bottom'};
    yf    = [1.12 1/1.10 1.10];              % vertical offset on the log axis
    for p = 1:2
        ax = nexttile(t);  hold(ax,'on');  grid(ax,'on');  box(ax,'on');  set(ax,'YScale','log','FontSize',8);
        hl = gobjects(0);  nm = {};
        for q = 1:numel(fams)
            [tf,loc] = ismember(fams{q},modes);  loc = loc(tf);  lab = famLabs{q}(tf);
            if isempty(loc), continue; end
            c = cols(strcmp(modes,famKeys{q}),:);
            hl(end+1) = plot(ax,EQL(xs(p),loc),EQL(jG,loc),style{q},'Color',c,'LineWidth',1.2, ...
                'MarkerSize',4,'MarkerFaceColor',c); %#ok<AGROW>
            nm{end+1} = famNames{q}; %#ok<AGROW>
            for j = 1:numel(loc)
                switch side{q}
                    case 'left',  txt = [' ' lab{j}];
                    case 'right', txt = [lab{j} ' '];
                    otherwise,    txt = lab{j};
                end
                text(ax,EQL(xs(p),loc(j)),EQL(jG,loc(j))*yf(q),txt,'FontSize',7,'Color',c, ...
                    'HorizontalAlignment',side{q},'VerticalAlignment',va{q});
            end
        end
        for i = find(ismember(modes,single))
            if isnan(EQL(xs(p),i)) || isnan(EQL(jG,i)), continue; end
            hl(end+1) = plot(ax,EQL(xs(p),i),EQL(jG,i),mk{i},'MarkerSize',5,'MarkerFaceColor',cols(i,:), ...
                'MarkerEdgeColor','k'); %#ok<AGROW>
            nm{end+1} = labels{i}; %#ok<AGROW>
        end
        ylim(ax,[1 100]);  xlabel(ax,xn{p});  ylabel(ax,'BER under gamma 0.9 (%)');
        title(ax,sprintf('(%c)',char('a'+p-1)),'FontSize',8,'FontWeight','normal');
        if p == 1, lg = legend(ax,hl,strrep(nm,'\mu','\mu'),'NumColumns',3,'FontSize',8,'Box','off'); end
    end
    lg.Layout.Tile = 'south';
    savePaper(f,fname);
end

function f = paperFig(wCm,hCm)
    f = figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 wCm hCm], ...
        'PaperUnits','centimeters','PaperSize',[wCm hCm],'PaperPosition',[0 0 wCm hCm]);
end

function savePaper(f,fname)
    set(findall(f,'Type','axes'),'TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1);
    drawnow;
    try
        exportgraphics(f,fname,'ContentType','vector');
    catch
        print(f,fname,'-dpdf','-painters');
    end
    close(f);
end
