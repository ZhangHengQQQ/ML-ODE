% This code is used to measure the performance of the network constructed by the model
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