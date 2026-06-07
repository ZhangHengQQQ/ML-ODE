% This code is used to calculate the similarity between the network constructed from real data and the reference network
function [ACC, F1, FPR, TPR, AUC] = real_data_performance(RNet, cell_type)
label_name = {'label_DoRothEA', 'label_KEGG', 'label_RegNetwork', 'label_TRRUST'};
label_set = cell(1, length(label_name));
ACC = cell(1, length(label_name));
F1 = cell(1, length(label_name));
FPR = cell(1, length(label_name));
TPR = cell(1, length(label_name));
AUC = cell(1, length(label_name));
for i = 1:length(label_name)
    T = readtable(['../real_data/data/', label_name{i}, '_', cell_type]);
    headers = T.Properties.VariableNames(2:end);
    index = T{:,1};
    label_set{i} = T{:,2:end};
    [ACC{i}, F1{i}, FPR{i}, TPR{i}, AUC{i}] = performance(label_set{i}, RNet);
end



end
function [ACC, F1, FPR, TPR, AUC] = performance(Label, RNet)
idx = eye(size(Label));
Label = Label(:); RNet = abs(RNet(:)); idx = logical(idx(:));
Label(idx) = []; RNet(idx) = [];
[FPR,TPR,T, AUC] = perfcurve(Label,RNet,1);
ACC = zeros(1,length(T)); F1 = zeros(1,length(T));
for i=1:length(T)
    Rr = RNet;
    Rr(Rr < T(i)) = 0;
    [ACC(i), F1(i)] = classification_result(Label, Rr);
end
end

%%
function [accuracy, f1_score] = classification_result(true_labels, predicted_scores)
predicted_labels = double(logical(predicted_scores));
[C, ~] = confusionmat(true_labels, predicted_labels, "Order", [1,0]);
TP = C(1,1); % True Positive
TN = C(2,2); % True Negative
FP = C(2,1); % False Positive
FN = C(1,2); % False Negative
accuracy = (TP + TN) / sum(C(:));
precision = TP / (TP + FP);
recall = TP / (TP + FN);
f1_score = 2 * (precision * recall) / (precision + recall);
end