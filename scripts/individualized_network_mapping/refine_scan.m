function [labels,refined_scores] = refine_scan(X,Pz,spatial,labels)

% Reassign vertices with SCAN spatial probability > 0.
% Each eligible network is compared at its own template Z > 2 connections.

roi = find(spatial(:,17)>0); % Find all possible SCAN vtx to refine
nnet = size(Pz,2);

% define thresholded templates for all networks
template_idx = cell(1,nnet);
for j=1:nnet
    template_idx{j} = find(Pz(:,j)>2);
end

% recheck all SCAN roi vtxs against threholded templates
refined_scores = nan(numel(roi),nnet,'single');

for i = 1:256:numel(roi)
    subset = i:min(i+255,numel(roi));
    rows = roi(subset);
    fc_block = X(rows,:) * X';
    subject = zscore(fc_block,0,2); % z-score each full-cortex FC profile
    for j = 1:nnet
        thresh_net_idx = template_idx{j};
        a = subject(:,thresh_net_idx);
        b = Pz(thresh_net_idx,j)';
        grand = (mean(a,2)+mean(b))/2;
        within = (a+b)/2;
        ss_within = sum((a-within).^2+(b-within).^2,2);
        ss_total = sum((a-grand).^2+(b-grand).^2,2);
        refined_scores(subset,j) = 1-ss_within./ss_total;
    end
    fprintf('Matched %d / %d vertices\n',subset(end),numel(roi));
end
refined_scores(spatial(roi,:) == 0) = -Inf;
[~, winners] = max(refined_scores, [], 2);
labels(roi) = winners;
end
