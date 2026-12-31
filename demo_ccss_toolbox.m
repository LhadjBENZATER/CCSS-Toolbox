function scores = demo_ccss_toolbox(makePlot,trials)
%DEMO_CCSS_TOOLBOX Paired MATLAB demonstration, separate from Python results.
%   Run from the CCSS-Toolbox folder: scores = demo_ccss_toolbox
%   scores = demo_ccss_toolbox(false,100) skips plotting.
if nargin<1, makePlot=true; end
if nargin<2, trials=20; end
validateattributes(trials,{'numeric'},{'integer','scalar','positive'});
root=fileparts(mfilename('fullpath')); addpath(fullfile(root,'matlab'));
N=128; M=64; K=6; L=4; db=-15:5:10;
gains=[1 1 1 1;1 -1 1 -1];
names={'Aligned','Balanced phases'}; methods={'MRMP','SOMP'};
labels={'MRMP','MRMP + VDS','SOMP','SOMP + VDS'};
f1=zeros(trials,numel(db),4,2);
for t=1:trials
    [A,x,W]=ccss.synthetic(20261231+t-1,N,M,K,L);
    for c=1:2
        clean=(A*x)*gains(c,:);
        p=mean(abs(clean(:)).^2);
        for j=1:numel(db)
            Y=clean+sqrt(p*10^(-db(j)/10))*W;
            views={Y,ccss.vds(Y)};
            for h=1:4
                r=ccss.recover(A,views{1+mod(h-1,2)},K,methods{ceil(h/2)});
                stats=ccss.metrics(x~=0,r.mask);
                f1(t,j,h,c)=stats.f1;
            end
        end
    end
end
meanF1=squeeze(mean(f1,1));
scores=struct('snrDb',db,'caseNames',{names},'methods',{labels},'trialF1',f1,'meanF1',meanF1);
for c=1:2
    fprintf('%s at -5 dB, MRMP %.3f -> %.3f, SOMP %.3f -> %.3f\n',names{c},meanF1(3,:,c));
end
if makePlot
    figure('Color','w','Name','CCSS-Toolbox | Phase sensitivity','Position',[80 80 1060 465]);
    pal=[0.04 0.46 0.46;0.72 0.30 0.10];
    for c=1:2
        subplot(1,2,c); hold on;
        styles={'--o','-o','--s','-s'};
        for h=1:4
            plot(db,meanF1(:,h,c),styles{h},'Color',pal(ceil(h/2),:),'LineWidth',1.6);
        end
        title(names{c}); xlabel('Measurement SNR (dB)'); ylabel('Mean bin F1');
        grid on; ylim([0 1.03]); legend(labels,'Location','southeast');
    end
end
end
