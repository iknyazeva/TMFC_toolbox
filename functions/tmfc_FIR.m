function sub_check = tmfc_FIR(tmfc,start_sub,end_sub)

% ========= Task-Modulated Functional Connectivity (TMFC) toolbox =========
%
% Estimates FIR GLM and saves residual time-series images in Float32 format
% instead of Float64 to save disk space and reduce computation time.
%
% FIR task regression is used to remove co-activations from BOLD time series.
% Co-activations are simultaneous (de)activations without communication
% between brain regions.
%
% This function uses SPM.mat file (which contains the specification of the
% 1st-level GLM) to specify and estimate 1st-level GLM with FIR basis
% functions.
%
% FIR model regresses out: (1) co-activations with arbitrary hemodynamic
% response shapes and (2) confounds specified in the original SPM.mat file
% (e.g., motion, physiological noise, etc).
%
% Residual time series (Res_*.nii images stored in FIR_regression folder)
% can be further used for FC analysis to control for spurious inflation of
% FC estimates due to co-activations. TMFC toolbox uses residual images in
% two cases: (1) to calculate background connectivity (BGFC), (2) to
% calculate LSS GLMs after FIR regression and use them for BSC after FIR.
%
% GLMs are specified and estimated in memory. Residuals are written during
% parameter estimation.
%
% Note: Parametric or time modulators present in the original GLMs will be
% removed from the FIR GLMs.
%
% FORMAT [sub_check] = tmfc_FIR(tmfc)
% Run a function starting from the first subject in the list.
%
%   tmfc.subjects.path     - Paths to individual SPM.mat files
%   tmfc.subjects.name     - Subject names within the TMFC project
%   tmfc.project_path      - Path where all results will be saved
%   tmfc.defaults.parallel - 0 or 1 (sequential or parallel computing)
%   tmfc.defaults.nWorkers - Requested maximum number of active workers (default: 4)
%   tmfc.defaults.maxmem   - Memory budget per worker (default: 2^32 = 4 GiB)
%   tmfc.defaults.headless - True or false (disable GUI and waitbars)
%   tmfc.defaults.ufp      - F-test p-threshold for ReML voxel selection
%                            If no voxels pass, relax to 0.05 and then 1.
%   tmfc.FIR.window        - FIR window length (in seconds)
%   tmfc.FIR.bins          - Number of FIR time bins
%
% FORMAT [sub_check] = tmfc_FIR(tmfc,start_sub)
% Run the function starting from a specific subject in the path list.
%
%   tmfc           - As above
%   start_sub      - Subject number in the list to start computations from
%
% FORMAT [sub_check] = tmfc_FIR(tmfc,start_sub,end_sub)
% Run the function for a specified range of subjects (inclusive).
%
%   tmfc           - As above
%   start_sub      - First subject number
%   end_sub        - Last subject number
%
% =========================================================================
% Copyright (C) 2026 Ruslan Masharipov
% License: GPL-3.0-or-later
% Contact: masharipov@ihb.spb.ru


% Check subject range and defaults
if nargin < 2 || isempty(start_sub)
    start_sub = 1;
end
if ~isfield(tmfc,'defaults'), tmfc.defaults = struct(); end
if ~isfield(tmfc.defaults,'headless') || isempty(tmfc.defaults.headless), tmfc.defaults.headless = false; end
if ~isfield(tmfc.defaults,'parallel') || isempty(tmfc.defaults.parallel), tmfc.defaults.parallel = 0; end
if ~isfield(tmfc.defaults,'nWorkers') || isempty(tmfc.defaults.nWorkers)
    tmfc.defaults.nWorkers = 4;
end
if ~isfield(tmfc.defaults,'maxmem') || isempty(tmfc.defaults.maxmem)
    tmfc.defaults.maxmem = 2^32;
end
if ~isfield(tmfc.defaults,'ufp') || isempty(tmfc.defaults.ufp)
    tmfc.defaults.ufp = 1;
end
validateattributes(tmfc.defaults.headless,{'numeric','logical'},{'real','finite','scalar'});
if tmfc.defaults.headless ~= 0 && tmfc.defaults.headless ~= 1
    error('tmfc_FIR:Headless','headless must be 0 or 1.');
end
validateattributes(tmfc.defaults.parallel,{'numeric','logical'},{'real','finite','scalar'});
if tmfc.defaults.parallel ~= 0 && tmfc.defaults.parallel ~= 1
    error('tmfc_FIR:Parallel','parallel must be 0 or 1.');
end
validateattributes(tmfc.defaults.nWorkers,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(tmfc.defaults.maxmem,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(tmfc.defaults.ufp,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
showGUI = ~tmfc.defaults.headless && usejava('desktop');
nW = double(tmfc.defaults.nWorkers);
maxmem = double(tmfc.defaults.maxmem);
tmfc.defaults.maxmem = maxmem;
nSub = numel(tmfc.subjects);
if nargin < 3 || isempty(end_sub)
    end_sub = nSub;
end
validateattributes(start_sub,{'numeric'},{'scalar','integer','>=',1,'<=',nSub});
validateattributes(end_sub,{'numeric'},{'scalar','integer','>=',start_sub,'<=',nSub});
nSubRun = end_sub-start_sub+1;
sub_check = zeros(1,nSub);
if nargin < 3 && start_sub > 1
    sub_check(1:start_sub-1) = 1;
end
if ~isfield(tmfc.subjects,'name')
    for iSub = 1:nSub
        tmfc.subjects(iSub).name = sprintf('Subject_%04d',iSub);
    end
end

% Initialize SPM
spm('defaults','fmri');
spm_get_defaults('cmdline',true);

% Select sequential or parallel computations
useParSub = false;
if tmfc.defaults.parallel == 1 && nW > 1 && nSubRun > 1
    nW = tmfc_FIR_parallel_workers(min(nW,nSubRun),maxmem);
    useParSub = nW > 1;
end

% Initialize GUI progress
D = []; w = [];
start_time = tic;
if showGUI
    cleanupObj = onCleanup(@unfreeze_after_ctrl_c);
    try
        figure(findobj('Tag','TMFC_GUI'));
        main_GUI = guidata(findobj('Tag','TMFC_GUI'));
        set(main_GUI.TMFC_GUI_S8,'String','Updating...', ...
            'ForegroundColor',[0.772 0.353 0.067]);
    end
    if ~useParSub
        w = waitbar(0,'Please wait...','Name','FIR task regression','Tag','tmfc_waitbar');
    else
        try % Waitbar for MATLAB R2017a and higher
            D = parallel.pool.DataQueue;
            w = waitbar(0,'Please wait...','Name','FIR task regression','Tag','tmfc_waitbar');
            afterEach(D,@tmfc_FIR_parfor_waitbar);
            tmfc_FIR_parfor_waitbar(w,nSubRun);
        catch % No waitbar for MATLAB R2016b and earlier
            D = [];
            opts = struct('WindowStyle','non-modal','Interpreter','tex');
            w = warndlg({'\fontsize{12}Sorry, waitbar progress update is not available for parallel computations in MATLAB R2016b and earlier.',[],...
                'Please wait until all computations are completed.',[],...
                'If you want to interrupt computations:',...
                '   1) Do not close this window;',...
                '   2) Select MATLAB main window;',...
                '   3) Press Ctrl+C.'},'Please wait...',opts);
        end
    end
end

% -------------------------------------------------------------------------
% Subject loop
% -------------------------------------------------------------------------
% ======================= Sequential computing ============================
if ~useParSub
    for iSub = start_sub:end_sub
        sub_check(iSub) = tmfc_FIR_one_subject(tmfc,iSub);
        if showGUI
            try
                main_GUI = guidata(findobj('Tag','TMFC_GUI'));
                set(main_GUI.TMFC_GUI_S8,'String',[num2str(iSub) '/' num2str(nSub) ' done'], ...
                    'ForegroundColor',[0.219 0.341 0.137]);
                count_sub = iSub-start_sub+1;
                time_remaining = toc(start_time)/count_sub*(end_sub-iSub);
                hms = fix(mod(time_remaining,[0 3600 60])./[3600 60 1]);
                progress = count_sub/nSubRun;
                waitbar(progress,w,[num2str(progress*100,'%.f') '%, ' ...
                    num2str(hms(1),'%02.f') ':' num2str(hms(2),'%02.f') ':' ...
                    num2str(hms(3),'%02.f') ' [hr:min:sec] remaining']);
            end
        end
        fprintf('FIR: subject %d/%d completed (%.1f min).\n',iSub,end_sub,toc(start_time)/60);
    end
% ======================== Parallel computing =============================
else
    parfor (iSub = start_sub:end_sub,nW)
        sub_check(iSub) = tmfc_FIR_one_subject(tmfc,iSub);
        if showGUI && ~isempty(D)
            try, send(D,[]); end
        end
    end
    if showGUI
        try
            main_GUI = guidata(findobj('Tag','TMFC_GUI'));
            set(main_GUI.TMFC_GUI_S8,'String',[num2str(end_sub) '/' num2str(nSub) ' done'], ...
                'ForegroundColor',[0.219 0.341 0.137]);
        end
    end
    fprintf('FIR: %d subjects completed (%.1f min).\n',nSubRun,toc(start_time)/60);
end
% Close waitbar
if showGUI
    try, delete(w); end
end

function unfreeze_after_ctrl_c()
    try
        delete(findall(0,'type','figure','Tag', 'tmfc_waitbar'));
        GUI = guidata(findobj('Tag','TMFC_GUI'));
        set([GUI.TMFC_GUI_B1, GUI.TMFC_GUI_B2, GUI.TMFC_GUI_B3, GUI.TMFC_GUI_B4,...
           GUI.TMFC_GUI_B5a, GUI.TMFC_GUI_B5b, GUI.TMFC_GUI_B6, GUI.TMFC_GUI_B7,...
           GUI.TMFC_GUI_B8, GUI.TMFC_GUI_B9, GUI.TMFC_GUI_B10, GUI.TMFC_GUI_B11,...
           GUI.TMFC_GUI_B12a,GUI.TMFC_GUI_B12b,GUI.TMFC_GUI_B13a,GUI.TMFC_GUI_B13b,...
           GUI.TMFC_GUI_B14a, GUI.TMFC_GUI_B14b], 'Enable', 'on');
    end
end
end

%% ========================================================================

%--------------------------------------------------------------------------
% FIR for one subject
%--------------------------------------------------------------------------
function ok = tmfc_FIR_one_subject(tmfc,iSub)
    cd(tmfc.project_path);
    restoreDir = onCleanup(@() cd(tmfc.project_path));
    ok = 0;
    tmp = load(tmfc.subjects(iSub).path,'SPM');
    SPM = tmp.SPM;
    clear tmp
    isConcat = numel(SPM.nscan) ~= numel(SPM.Sess);
    concatScans = SPM.nscan;
    isRWLS = strcmpi(SPM.xVi.form,'wls');
    subdir = fullfile(tmfc.project_path,'FIR_regression',tmfc.subjects(iSub).name);
    if exist(subdir,'dir'), rmdir(subdir,'s'); end
    mkdir(subdir);
    job = struct();
    job.dir = {subdir};
    job.timing.units = SPM.xBF.UNITS;
    job.timing.RT = SPM.xY.RT;
    job.timing.fmri_t = SPM.xBF.T;
    job.timing.fmri_t0 = SPM.xBF.T0;

    for jSess = 1:length(SPM.Sess)

        % Functional images
        if isConcat == 0
            for kImage = 1:SPM.nscan(jSess)
                job.sess(jSess).scans{kImage,1} = ...
                    [SPM.xY.VY(SPM.Sess(jSess).row(kImage)).fname ',' ...
                    num2str(SPM.xY.VY(SPM.Sess(jSess).row(kImage)).n(1))];
            end
        else
            for kImage = 1:size(SPM.xY.VY,1)
                job.sess(jSess).scans{kImage,1} = ...
                    [SPM.xY.VY(SPM.Sess(jSess).row(kImage)).fname ',' ...
                    num2str(SPM.xY.VY(SPM.Sess(jSess).row(kImage)).n(1))];
            end
        end

        job.sess(jSess).cond = struct('name',{},'onset',{},'duration',{},'tmod',{},'pmod',{},'orth',{});

        % Conditions
        kCond2 = 0;
        RT   = SPM.xY.RT;
        if isConcat
            runScans = SPM.nscan(:)';
        else
            runScans = numel(SPM.Sess(jSess).row);
        end
        tStart = [0 cumsum(runScans(1:end-1))] * RT;
        tMax = (cumsum(runScans)-1) * RT - tmfc.FIR.window;

        for kCond = 1:length(SPM.Sess(jSess).U)

            ons = SPM.Sess(jSess).U(kCond).ons;

            % Convert onsets to seconds
            if strcmpi(SPM.xBF.UNITS,'scans')
                ons_sec = ons * RT;
            else
                ons_sec = ons;
            end

            % Keep onsets with a complete FIR window within each run
            keep = false(size(ons_sec));
            for jRun = 1:numel(runScans)
                keep = keep | (ons_sec >= tStart(jRun) & ons_sec <= tMax(jRun));
            end
            if ~any(keep)
                continue
            end

            kCond2 = kCond2 + 1;

            job.sess(jSess).cond(kCond2).name = SPM.Sess(jSess).U(kCond).name{1};
            job.sess(jSess).cond(kCond2).onset = ons(keep);
            job.sess(jSess).cond(kCond2).duration = 0;
            job.sess(jSess).cond(kCond2).tmod = 0;
            job.sess(jSess).cond(kCond2).pmod = struct('name', {}, 'param', {}, 'poly', {});
            job.sess(jSess).cond(kCond2).orth = 1;
        end

        clear kCond2 RT runScans tStart tMax jRun ons ons_sec keep

        job.sess(jSess).regress = struct('name',{},'val',{});
        % Confounds
        for kConf = 1:length(SPM.Sess(jSess).C.name)
            job.sess(jSess).regress(kConf).name = SPM.Sess(jSess).C.name{1,kConf};
            job.sess(jSess).regress(kConf).val = SPM.Sess(jSess).C.C(:,kConf);
        end

        job.sess(jSess).multi = {''};
        job.sess(jSess).multi_reg = {''};
        job.sess(jSess).hpf = SPM.xX.K(jSess).HParam;
    end

    job.fact = struct('name', {}, 'levels', {});
    job.bases.fir.length = tmfc.FIR.window;
    job.bases.fir.order = tmfc.FIR.bins;
    job.volt = 1;
    job.global = SPM.xGX.iGXcalc;
    job.mthresh = SPM.xM.gMT;

    if isfield(SPM.xM,'VM') && ~isempty(SPM.xM.VM)
        job.mask = {SPM.xM.VM.fname};
    else
        job.mask = {''};
    end

    if any(strcmpi(SPM.xVi.form,{'i.i.d','i.i.d.','none'}))
        job.cvi = 'None';
    elseif strcmpi(SPM.xVi.form,'FAST')
        job.cvi = 'FAST';
    else
        job.cvi = 'AR(1)';
    end

    % Specify FIR GLM
    SPM = tmfc_fmri_spec(job);
    if isConcat, SPM = tmfc_fmri_concatenate(SPM,concatScans); end
    SPM.swd = subdir;
    if isRWLS
        SPM.xVi.form = 'wls';
        nScan = size(SPM.xX.X,1);
        SPM.xVi.Vi = cell(1,nScan);
        for j = 1:nScan
            SPM.xVi.Vi{j} = sparse(j,j,1,nScan,nScan);
        end
        if isfield(SPM.xVi,'V'), SPM.xVi = rmfield(SPM.xVi,'V'); end
    end

    % Estimate FIR GLM
    cd(subdir);
    SPM = tmfc_FIR_estimate(SPM,tmfc.defaults,isRWLS);
    info = whos('SPM');
    if info.bytes >= 2^31
        save('SPM.mat','SPM','-v7.3');
    else
        save('SPM.mat','SPM','-v6');
    end
    % Save GLM batch after successful estimation
    matlabbatch = {struct('spm',struct('stats',struct('fmri_spec',job)))};
    save('_tmp_GLM_batch.mat','matlabbatch');
    [moved,msg] = movefile('_tmp_GLM_batch.mat','GLM_batch.mat','f');
    if ~moved, error('tmfc_FIR:Publish','Failed to publish GLM batch: %s',msg); end
    ok = 1;
end

%--------------------------------------------------------------------------
% Estimate FIR GLM and save residuals
%--------------------------------------------------------------------------
function SPM = tmfc_FIR_estimate(SPM,defaults,isRWLS)
    % Adapted from SPM25 spm_spm and spm_est_non_sphericity (Karl Friston &
    % Guillaume Flandin, Wellcome Centre for Human Neuroimaging, 1994-2022)
    % and rWLS v4.1 (Diedrichsen & Shadmehr, 2006). GPL-3.0-or-later.

    VY = SPM.xY.VY;
    if spm_mesh_detect(VY)
        error('tmfc_FIR:Surface','FIR estimation currently supports NIfTI volumes only.');
    end
    for j = 1:numel(VY)
        if ~spm_existfile(VY(j).fname)
            error('tmfc_FIR:MissingFile','File not found: %s',VY(j).fname);
        end
        VY(j).private.dat.scl_slope = VY(j).pinfo(1);
        VY(j).private.dat.scl_inter = VY(j).pinfo(2);
    end
    spm_check_orientations(VY);
    DIM = VY(1).dim;
    M = VY(1).mat;
    SPM.xY.VY = VY;
    xX = SPM.xX;
    xVi = SPM.xVi;
    xM = SPM.xM;
    [nScan,nBeta] = size(xX.X);
    if numel(VY) ~= nScan || numel(xM.TH) ~= nScan
        error('tmfc_FIR:ScanMismatch','Design, scan count and masking thresholds must agree.');
    end
    maxmem = defaults.maxmem;
    N = prod(DIM);
    % Split data into chunks
    chunkVox = floor(maxmem/(8*(8*nScan+2*nBeta)));
    if chunkVox < 1
        error('tmfc_FIR:Memory','maxmem is too small for one voxel time series.');
    end
    chunkVox = min(N,chunkVox);
    nChunks = ceil(N/chunkVox);
    blocks = repmat(struct('range',[],'indices',[],'Y',[]),nChunks,1);
    for b = 1:nChunks
        blocks(b).range = (b-1)*chunkVox+1:min(b*chunkVox,N);
    end
    explicitMask = tmfc_FIR_explicit_mask(xM.VM,DIM,M);
    nanrep = spm_type(VY(1).dt(1),'nanrep');
    mask = false(DIM);
    needReML = ~isfield(xVi,'V');
    cached = false;

    % Estimate temporal non-sphericity and cache raw functional data
    %----------------------------------------------------------------------
    if needReML
        if isfield(xX,'W'), W0 = xX.W; else, W0 = []; end
        if isempty(W0)
            X0 = spm_filter(xX.K,xX.X);
        else
            X0 = spm_filter(xX.K,W0*xX.X);
        end
        xKXs = spm_sp('Set',X0);
        xKXs.X = full(xKXs.X);
        if isfield(xVi,'Fcontrast')
            fc = spm_FcUtil('Set','User-specified contrast','F','c',xVi.Fcontrast,xKXs);
        else
            fc = spm_FcUtil('Set','effects of interest','F','iX0',[xX.iB xX.iG],xKXs);
        end
        A = [];
        if isempty(fc(1).c)
            trMV = 1;
        else
            X1o = spm_FcUtil('X1o',fc(1),xKXs);
            trMV = spm_SpUtil('trMV',X1o);
            A = spm_FcUtil('Hsqr',fc(1),xKXs)*spm_sp('x-',xKXs);
        end
        trRV = spm_SpUtil('trRV',xKXs);
        UFp = defaults.ufp;
        disableF = isRWLS || (isfield(xVi,'VM') && ~isempty(xVi.VM));
        covarianceMask = [];
        if isfield(xVi,'VM') && ~isempty(xVi.VM)
            covarianceMask = tmfc_FIR_explicit_mask(xVi.VM,DIM,M);
        end
        if disableF || isempty(A)
            ufp_try = UFp;
        elseif UFp < 0.05
            ufp_try = [UFp 0.05 1];
        elseif UFp < 1
            ufp_try = [UFp 1];
        else
            ufp_try = UFp;
        end
        % Cache raw functional data within half of maxmem
        cached = true;
        cachedBytes = 0;
        for attempt = 1:numel(ufp_try)
            if disableF
                UF = 0;
            else
                UF = spm_invFcdf(1-ufp_try(attempt),[trMV,trRV]);
            end
            Cy = zeros(nScan,nScan);
            nSelected = 0;
            for b = 1:nChunks
                ix = blocks(b).range;
                if attempt == 1
                    [Y,cmask] = tmfc_FIR_read_masked(VY,ix,explicitMask(ix),xM,nanrep);
                    mask(ix) = cmask;
                    blocks(b).indices = ix(cmask);
                    if cached
                        cachedBytes = cachedBytes + 8*numel(Y);
                        if cachedBytes <= maxmem/2
                            blocks(b).Y = Y;
                        else
                            cached = false;
                            for q = 1:b, blocks(q).Y = []; end
                        end
                    end
                else
                    Y = tmfc_FIR_read_block(VY,blocks(b),cached);
                end
                if isempty(Y), continue; end
                if isempty(W0)
                    KY = spm_filter(xX.K,Y);
                else
                    KY = spm_filter(xX.K,W0*Y);
                end
                ResSS = sum(spm_sp('r',xKXs,KY).^2,1);
                if isempty(A)
                    selected = true(1,size(Y,2));
                else
                    ESS = sum((A*KY).^2,1);
                    selected = ESS/trMV > UF*ResSS/trRV;
                end
                if ~isempty(covarianceMask)
                    selected = selected & reshape(covarianceMask(blocks(b).indices),1,[]);
                end
                if any(selected)
                    weights = sqrt(trRV./ResSS(selected));
                    Yw = bsxfun(@times,Y(:,selected),weights);
                    Cy = Cy + Yw*Yw';
                    nSelected = nSelected + nnz(selected);
                    clear Yw
                end
                clear Y KY ResSS ESS weights selected
            end
            if ~any(mask(:))
                error('tmfc_FIR:EmptyMask','Please check your data: there are no in-mask voxels.');
            end
            if nSelected > 0
                if attempt > 1
                    warning('tmfc_FIR:ReMLFallback', ...
                        'ReML voxel selection: ufp relaxed from %g to %g (%d voxels) in %s.', ...
                        UFp,ufp_try(attempt),nSelected,SPM.swd);
                end
                break;
            elseif attempt < numel(ufp_try)
                warning('tmfc_FIR:ReMLRetry', ...
                    'No ReML voxels at ufp = %g in %s. Retrying with ufp = %g.', ...
                    ufp_try(attempt),SPM.swd,ufp_try(attempt+1));
            end
        end
        if nSelected == 0
            error('tmfc_FIR:ReMLMask','Please check your data: there are no significant voxels for ReML.');
        end
        Cy = Cy/nSelected;
        [V,h] = tmfc_FIR_reml(Cy,xX,xVi,isRWLS);
        xVi.V = V*nScan/trace(V);
        xVi.h = h;
        xVi.Cy = Cy;
        if isRWLS
            xVi.UFp = Inf;
        elseif ~isempty(covarianceMask)
            xVi.UFp = NaN;
        else
            xVi.UFp = ufp_try(attempt);
        end
        fprintf('FIR: ReML selected %d voxels; raw-data cache: %d.\n',nSelected,cached);
        clear Cy V h X0 W0 xKXs fc A X1o covarianceMask
    end

    % Whitening, parameter covariance and effective degrees of freedom
    %----------------------------------------------------------------------
    if isfield(xX,'W') && ~isempty(xX.W)
        W = xX.W;
    else
        W = spm_sqrtm(spm_inv(xVi.V));
        W = W.*(abs(W)>1e-6);
        xX.W = sparse(W);
    end
    xX.xKXs = spm_sp('Set',spm_filter(xX.K,W*xX.X));
    xX.xKXs.X = full(xX.xKXs.X);
    xX.pKX = spm_sp('x-',xX.xKXs);
    erdf = spm_SpUtil('trRV',xX.xKXs);
    xX.V = spm_filter(xX.K,spm_filter(xX.K,W*xVi.V*W')');
    [xX.trRV,xX.trRVRV] = spm_SpUtil('trRV',xX.xKXs,xX.V);
    xX.erdf = xX.trRV^2/xX.trRVRV;
    xX.Bcov = xX.pKX*xX.V*xX.pKX';

    % Initialize output images
    %----------------------------------------------------------------------
    ext = spm_file_ext;
    VM = tmfc_FIR_header(['mask' ext],DIM,M,'uint8','spm_spm:resultant analysis mask');
    VM = spm_data_hdr_write(VM);
    Vbeta = repmat(tmfc_FIR_header('',DIM,M,'float32',''),1,nBeta);
    for j = 1:nBeta
        Vbeta(j).fname = [sprintf('beta_%04d',j) ext];
        Vbeta(j).descrip = sprintf('spm_spm:beta (%04d) - %s',j,xX.name{j});
    end
    Vbeta = spm_data_hdr_write(Vbeta);
    VResMS = tmfc_FIR_header(['ResMS' ext],DIM,M,'float64','spm_spm:Residual sum-of-squares');
    VResMS = spm_data_hdr_write(VResMS);
    VRes = repmat(tmfc_FIR_header('',DIM,M,'float32',''),1,nScan);
    for j = 1:nScan
        VRes(j).fname = [sprintf('Res_%04d',j) ext];
        VRes(j).descrip = sprintf('Residuals (%04d)',j);
    end
    VRes = spm_data_hdr_write(VRes);
    nSres = min(nScan,64);
    iRes = round(linspace(1,nScan,nSres))';
    VResI = repmat(tmfc_FIR_header('',DIM,M,'float64',''),1,nSres);
    % Store temporary standardized residuals in RAM if possible
    resInMem = 8*N*nSres <= maxmem/8;
    for j = 1:nSres
        VResI(j).fname = [sprintf('ResI_%04d',j) ext];
        VResI(j).descrip = sprintf('spm_spm:ResI (%04d)',j);
        if resInMem, VResI(j).dat = zeros(DIM); end
    end
    VResI = spm_data_hdr_write(VResI);
    if isRWLS
        ResStats = struct('s',zeros(nScan,1),'ss',zeros(nScan,1),'n',0);
    end

    % Estimate parameters and residuals
    %----------------------------------------------------------------------
    for b = 1:nChunks
        ix = blocks(b).range;
        if needReML
            cmask = mask(ix);
            Y = tmfc_FIR_read_block(VY,blocks(b),cached);
            blocks(b).Y = [];
        else
            [Y,cmask] = tmfc_FIR_read_masked(VY,ix,explicitMask(ix),xM,nanrep);
            mask(ix) = cmask;
        end
        VM = spm_data_write(VM,double(cmask(:)),ix);
        c = NaN(numel(ix),1);
        if isempty(Y)
            for j = 1:nBeta, Vbeta(j) = spm_data_write(Vbeta(j),c,ix); end
            VResMS = spm_data_write(VResMS,c,ix);
            for j = 1:nScan, VRes(j) = spm_data_write(VRes(j),c,ix); end
            for j = 1:nSres, VResI(j) = spm_data_write(VResI(j),c,ix); end
            continue;
        end
        KWY = spm_filter(xX.K,W*Y);
        clear Y
        beta = xX.pKX*KWY;
        res = spm_sp('r',xX.xKXs,KWY);
        ResSS = sum(res.^2,1);
        if isRWLS
            wres = bsxfun(@times,res,sqrt(xX.trRV./ResSS));
            ResStats.s = ResStats.s + sum(wres,2);
            ResStats.ss = ResStats.ss + sum(wres.^2,2);
            ResStats.n = ResStats.n + size(res,2);
            clear wres
        end
        for j = 1:nBeta
            c(cmask) = beta(j,:)';
            Vbeta(j) = spm_data_write(Vbeta(j),c,ix);
        end
        c(cmask) = (ResSS/xX.trRV)';
        VResMS = spm_data_write(VResMS,c,ix);
        for j = 1:nSres
            c(cmask) = (res(iRes(j),:)./sqrt(ResSS/erdf))';
            VResI(j) = spm_data_write(VResI(j),c,ix);
        end
        clear res ResSS
        res = KWY - xX.xKXs.X*double(single(beta));
        clear KWY beta
        for j = 1:nScan
            c(cmask) = res(j,:)';
            VRes(j) = spm_data_write(VRes(j),c,ix);
        end
        clear res
    end
    clear blocks explicitMask
    if ~any(mask(:))
        error('tmfc_FIR:EmptyMask','Please check your data: there are no in-mask voxels.');
    end

    % Estimate smoothness
    %----------------------------------------------------------------------
    [FWHM,VRpv,R] = spm_est_smoothness(VResI,VM,[nScan erdf]);
    for j = 1:nSres
        if exist(VResI(j).fname,'file'), spm_unlink(VResI(j).fname); end
    end
    clear VResI VRes

    % Update SPM structure
    %----------------------------------------------------------------------
    [x,y,z] = ind2sub(DIM,find(mask));
    xX.nKX = spm_DesMtx('sca',xX.xKXs.X,xX.name);
    SPM.xVol.XYZ = [x y z]';
    SPM.xVol.M = M;
    SPM.xVol.iM = inv(M);
    SPM.xVol.DIM = DIM';
    SPM.xVol.FWHM = FWHM;
    SPM.xVol.R = R;
    SPM.xVol.S = nnz(mask);
    SPM.xVol.VRpv = VRpv;
    SPM.Vbeta = Vbeta;
    SPM.VResMS = VResMS;
    SPM.VM = VM;
    SPM.xVi = xVi;
    SPM.xX = xX;
    SPM.xM = xM;
    SPM.xCon = struct([]);
    if isRWLS
        SPM.SPMid = spm('FnBanner','tmfc_spm_rwls_spm','$Rev: 4.0$');
    else
        SPM.SPMid = spm('FnBanner','spm_spm');
    end
    SPM.swd = pwd;
    if isRWLS, SPM.ResStats = ResStats; end
end

%--------------------------------------------------------------------------
% Explicit masks
%--------------------------------------------------------------------------
function mask = tmfc_FIR_explicit_mask(VM,DIM,M)
    mask = true(DIM);
    for m = 1:numel(VM)
        C = spm_bsplinc(VM(m),[0 0 0 0 0 0]');
        v = true(DIM);
        [x1,x2] = ndgrid(1:DIM(1),1:DIM(2));
        M2 = inv(M\VM(m).mat);
        for z = 1:DIM(3)
            y1 = M2(1,1)*x1+M2(1,2)*x2+(M2(1,3)*z+M2(1,4));
            y2 = M2(2,1)*x1+M2(2,2)*x2+(M2(2,3)*z+M2(2,4));
            y3 = M2(3,1)*x1+M2(3,2)*x2+(M2(3,3)*z+M2(3,4));
            v(:,:,z) = spm_bsplins(C,y1,y2,y3,[0 0 0 0 0 0]') > 0;
        end
        mask = mask & v;
    end
end

%--------------------------------------------------------------------------
% Read and mask functional data
%--------------------------------------------------------------------------
function [Y,cmask] = tmfc_FIR_read_masked(VY,ix,cmask,xM,nanrep)
    cmask = reshape(cmask,1,[]);
    Y = zeros(numel(VY),numel(ix));
    for j = 1:numel(VY)
        if ~any(cmask), break; end
        Y(j,cmask) = spm_data_read(VY(j),ix(cmask));
        cmask(cmask) = Y(j,cmask) > xM.TH(j);
        if xM.I && ~nanrep && xM.TH(j)<0
            cmask(cmask) = abs(Y(j,cmask)) > eps;
        end
    end
    cmask(cmask) = any(diff(Y(:,cmask),1));
    Y = Y(:,cmask);
end

%--------------------------------------------------------------------------
% Read masked data from RAM or disk
%--------------------------------------------------------------------------
function Y = tmfc_FIR_read_block(VY,block,cached)
    if cached
        Y = block.Y;
    else
        ix = block.indices;
        Y = zeros(numel(VY),numel(ix));
        if isempty(ix), return; end
        for j = 1:numel(VY)
            Y(j,:) = spm_data_read(VY(j),ix);
        end
    end
end

%--------------------------------------------------------------------------
% ReML estimation
%--------------------------------------------------------------------------
function [V,h] = tmfc_FIR_reml(Cy,xX,xVi,isRWLS)
    nScan = size(xX.X,1);
    if isstruct(xX.K)
        V = sparse(nScan,nScan);
        h = zeros(numel(xVi.Vi),1);
        for s = 1:numel(xX.K)
            rows = xX.K(s).row;
            Q = {}; p = [];
            for j = 1:numel(xVi.Vi)
                Qj = xVi.Vi{j}(rows,rows);
                if nnz(Qj)
                    Q{end+1} = Qj;
                    p(end+1) = j;
                end
            end
            Xp = xX.X(rows,:);
            if isfield(xX.K(s),'X0'), Xp = [Xp xX.K(s).X0]; end
            if isRWLS
                [Vp,hp] = tmfc_spm_rwls_reml(Cy(rows,rows),Xp,Q);
            else
                [Vp,hp] = spm_reml(Cy(rows,rows),Xp,Q);
            end
            V(rows,rows) = V(rows,rows)+Vp;
            h(p) = hp;
        end
    elseif isRWLS
        [V,h] = tmfc_spm_rwls_reml(Cy,xX.X,xVi.Vi);
    else
        [V,h] = spm_reml(Cy,xX.X,xVi.Vi);
    end
end

%--------------------------------------------------------------------------
% Output image header
%--------------------------------------------------------------------------
function V = tmfc_FIR_header(fname,DIM,M,type,description)
    V = struct('fname',fname,'dim',DIM, ...
        'dt',[spm_type(type) spm_platform('bigend')], ...
        'mat',M,'pinfo',[1 0 0]','descrip',description);
end

%--------------------------------------------------------------------------
% Select the number of parallel workers
%--------------------------------------------------------------------------
function nW = tmfc_FIR_parallel_workers(nW,maxmem)
    if ~license('test','Distrib_Computing_Toolbox')
        warning('tmfc_FIR:NoPCT','Parallel Computing Toolbox is unavailable. Switching to sequential computations.');
        nW = 1;
        return;
    end

    requested = nW;
    p = [];
    createdPool = false;
    try
        p = gcp('nocreate');
        if isa(p,'parallel.ThreadPool')
            error('tmfc_FIR:ThreadPool','FIR requires a process pool.');
        end

        % Limit workers by the pool size and available RAM
        if isempty(p)
            cluster = parcluster('local');
            nW = min(nW,cluster.NumWorkers);
        else
            nW = min(nW,p.NumWorkers);
        end
        localPool = isempty(p) || isa(p.Cluster,'parallel.cluster.Local');
        if localPool
            availableRAM = tmfc_FIR_available_ram();
            if isfinite(availableRAM)
                nW = min(nW,floor(0.8*availableRAM/maxmem));
            else
                warning('tmfc_FIR:UnknownRAM','Available physical RAM could not be determined.');
            end
        else
            warning('tmfc_FIR:RemoteRAM','RAM preflight is unavailable for the existing non-local pool.');
        end

        % Recheck RAM after opening a pool
        if nW > 1 && isempty(p)
            p = parpool(cluster,nW);
            createdPool = true;
            nW = min(nW,p.NumWorkers);
            availableRAM = tmfc_FIR_available_ram();
            if isfinite(availableRAM)
                nW = min(nW,floor(0.8*availableRAM/maxmem));
            end
        end
        if nW < 2
            if createdPool, delete(p); end
            warning('tmfc_FIR:Workers','Fewer than two workers available. Switching to sequential computations.');
            nW = 1;
        elseif nW < requested
            fprintf('FIR: number of active workers reduced from %d to %d.\n',requested,nW);
        end
    catch ME
        if createdPool
            try, delete(p); end
        end
        warning('tmfc_FIR:Pool','%s Switching to sequential computations.',ME.message);
        nW = 1;
    end
end

%--------------------------------------------------------------------------
% Available physical RAM (bytes)
%--------------------------------------------------------------------------
function availableRAM = tmfc_FIR_available_ram()
    availableRAM = NaN;
    try
        if ispc
            [~,sys] = memory;
            availableRAM = double(sys.PhysicalMemory.Available);
        elseif isunix && ~ismac && exist('/proc/meminfo','file') == 2
            info = fileread('/proc/meminfo');
            tok = regexp(info,'(?m)^MemAvailable:\s+(\d+)\s+kB','tokens','once');
            if ~isempty(tok)
                availableRAM = 1024*str2double(tok{1});
            end
        end
    catch
        availableRAM = NaN;
    end
    if ~isscalar(availableRAM) || ~isfinite(availableRAM) || availableRAM < 0
        availableRAM = NaN;
    end
end

%--------------------------------------------------------------------------
% Waitbar for parallel mode
%--------------------------------------------------------------------------
function tmfc_FIR_parfor_waitbar(waitbarHandle,iterations)
    persistent w nSub start_time count_sub
    if nargin == 2
        w = waitbarHandle;
        nSub = iterations;
        start_time = tic;
        count_sub = 0;
    else
        count_sub = count_sub+1;
        if ~isempty(w) && ishandle(w)
            elapsed_time = toc(start_time);
            time_per_sub = elapsed_time/count_sub;
            time_remaining = (nSub-count_sub)*time_per_sub;
            hms = fix(mod(time_remaining,[0 3600 60])./[3600 60 1]);
            try
                waitbar(count_sub/nSub,w,[num2str(count_sub/nSub*100,'%.f') '%, ' ...
                    num2str(hms(1),'%02.f') ':' num2str(hms(2),'%02.f') ':' ...
                    num2str(hms(3),'%02.f') ' [hr:min:sec] remaining']);
            end
        end
    end
end
