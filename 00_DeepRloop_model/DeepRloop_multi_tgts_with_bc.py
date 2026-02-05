import torch
import torch.nn as nn
import numpy as np


class DeepRloop_BC(nn.Module):
    def __init__(self,
                 input_length=601,
                 num_targets=27,
                 conv1_nus=300,
                 dropout=0.15,
                 ks1_len=19,
                 hidden_dim=1024,
                 bottleneck_dim=512,
                 batch_matrix=None
                 ):
        super(DeepRloop_BC, self).__init__()

        # Conv1
        self.conv1 = nn.Conv1d(in_channels=4, out_channels=conv1_nus, kernel_size=ks1_len,
                               stride=1, padding=(ks1_len-1)//2)  
        self.bn1 = nn.BatchNorm1d(num_features=conv1_nus)
        self.relu1 = nn.ReLU()
        self.pool1 = nn.MaxPool1d(kernel_size=3, ceil_mode=True)

        # Conv2
        self.conv2 = nn.Conv1d(in_channels=conv1_nus, out_channels=200,
                               kernel_size=11,
                               stride=1, padding=5)  
        self.bn2 = nn.BatchNorm1d(num_features=200)
        self.relu2 = nn.ReLU()
        self.pool2 = nn.MaxPool1d(kernel_size=4, ceil_mode=True)

        # Conv3
        self.conv3 = nn.Conv1d(in_channels=200, out_channels=200, kernel_size=7,
                               stride=1, padding=3)  
        self.bn3 = nn.BatchNorm1d(num_features=200)
        self.relu3 = nn.ReLU()
        self.pool3 = nn.MaxPool1d(kernel_size=4,ceil_mode=True)

        # flatten layer
        self.flatten = nn.Flatten()

        # 
        self._calculate_fc_input_features(input_length)

        # FC1
        self.fc1 = nn.Linear(self.fc_input_features, hidden_dim)
        self.bn_ln1 = nn.BatchNorm1d(hidden_dim)
        self.relu4 = nn.ReLU()
        self.dropout1 = nn.Dropout(dropout)

        # FC2
        self.fc2 = nn.Linear(hidden_dim, hidden_dim)
        self.bn_ln2 = nn.BatchNorm1d(hidden_dim)
        self.relu5 = nn.ReLU()
        self.dropout2 = nn.Dropout(dropout)

        # dimensionality reduction
        self.fc_bottleneck = nn.Sequential(
            nn.Linear(hidden_dim, bottleneck_dim),
            nn.GELU(),
            nn.Dropout(dropout)
        )

        # ---------- Dual path output ----------
        self.fc_main = nn.Linear(bottleneck_dim, num_targets)  # Main path
        # batch_matrix: Sample x Batch
        if batch_matrix is not None:
            # shape (num_batch_factors, num_targets)
            if hasattr(batch_matrix, "values"):
                batch_m = torch.tensor(batch_matrix.values, dtype=torch.float32)
            else:
                batch_m = torch.tensor(batch_matrix, dtype=torch.float32)

            # 
            if batch_m.shape[1] != num_targets:
                batch_m = batch_m.T  

            self.register_buffer("batch_info", batch_m)
            self.fc_batch = nn.Linear(bottleneck_dim,
                                      batch_m.shape[0])  
        else:
            self.batch_info = None
            self.fc_batch = None

        
        self.sigmoid = nn.Sigmoid()
        self.init_weight()

    def init_weight(self):
        for m in self.modules():	
            if isinstance(m, nn.Conv1d):	
                m.weight.data.normal_(0, 1)
            elif isinstance(m, nn.BatchNorm1d): 	
                m.weight.data.fill_(1)
                m.bias.data.zero_()

    def _calculate_fc_input_features(self, input_length):
        """Mock forward pass"""
        
        x = torch.randn(1, 4, input_length)

        
        x = self.pool1(self.relu1(self.bn1(self.conv1(x))))
        x = self.pool2(self.relu2(self.bn2(self.conv2(x))))
        x = self.pool3(self.relu3(self.bn3(self.conv3(x))))

        self.fc_input_features = int(x.numel())  

    def forward(self, x):
        # shape of x:(batch_size, 4, input_length)
        batch_size = x.size(0)

        # Conv1
        x = self.conv1(x)
        x = self.bn1(x)
        x = self.relu1(x)
        x = self.pool1(x)

        # Conv2
        x = self.conv2(x)
        x = self.bn2(x)
        x = self.relu2(x)
        x = self.pool2(x)

        # Conv3
        x = self.conv3(x)
        x = self.bn3(x)
        x = self.relu3(x)
        x = self.pool3(x)

        # flatten
        x = self.flatten(x)

        # FC
        x = self.fc1(x)
        x = self.bn_ln1(x)
        x = self.relu4(x)
        x = self.dropout1(x)
        x = self.fc2(x)
        x = self.bn_ln2(x)
        x = self.relu5(x)
        x = self.dropout2(x)

        # dimensionality reduction
        x = self.fc_bottleneck(x)

        # main path
        x_main = self.fc_main(x)

        # BC path
        if self.batch_info is not None:
            x_batch = self.fc_batch(x)                # (B, num_batches)
            x_batch = torch.matmul(x_batch, self.batch_info)  # (B, num_samples)
            out = x_main + x_batch
        else:
            out = x_main

        out = self.sigmoid(out)

        return out


if __name__ == "__main__":

    test_lengths = [601]

    for length in test_lengths:
        print(f"\nTesting with input length: {length}")

        batch_file = np.random.randint(0, 2, size=(20, 12))

        model = DeepRloop_BC(input_length=length,num_targets=20,conv1_nus=400,ks1_len=20,hidden_dim=2048,bottleneck_dim=512,batch_matrix=batch_file).cuda()

        input_tensor = torch.randn(2048, 4, length).cuda()

        output = model(input_tensor)

        print(f"Output shape: {output.shape}")
        print(f"FC input features: {model.fc_input_features}")