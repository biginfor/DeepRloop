import torch
import torch.nn as nn


# Binary CNN
class SimpleCNN(nn.Module):
    def __init__(self, input_length=600):
        super(SimpleCNN, self).__init__()

        # Conv1
        self.conv1 = nn.Conv1d(in_channels=4, out_channels=300, kernel_size=19,
                               stride=1, padding=9)  # padding=(19-1)//2=9
        self.bn1 = nn.BatchNorm1d(num_features=300)
        self.relu1 = nn.ReLU()
        self.pool1 = nn.MaxPool1d(kernel_size=3, ceil_mode=True)

        # Conv2
        self.conv2 = nn.Conv1d(in_channels=300, out_channels=200,
                               kernel_size=11,
                               stride=1, padding=5)  # padding=(11-1)//2=5
        self.bn2 = nn.BatchNorm1d(num_features=200)
        self.relu2 = nn.ReLU()
        self.pool2 = nn.MaxPool1d(kernel_size=4, ceil_mode=True)

        # Conv3
        self.conv3 = nn.Conv1d(in_channels=200, out_channels=200, kernel_size=7,
                               stride=1, padding=3)  # padding=(7-1)//2=3
        self.bn3 = nn.BatchNorm1d(num_features=200)
        self.relu3 = nn.ReLU()
        self.pool3 = nn.MaxPool1d(kernel_size=4,ceil_mode=True)

        # Input feature dimension of the fully connected layer
        self._calculate_fc_input_features(input_length)

        # fully connected layer
        self.fc1 = nn.Linear(self.fc_input_features, 1000)
        self.bn_ln1 = nn.BatchNorm1d(1000)
        self.relu4 = nn.ReLU()
        self.dropout1 = nn.Dropout(0.3)
        self.fc2 = nn.Linear(1000, 1000)
        self.bn_ln2 = nn.BatchNorm1d(1000)
        self.relu5 = nn.ReLU()
        self.dropout2 = nn.Dropout(0.3)
        self.fc3 = nn.Linear(1000, 2)  # Two targets
        #
        self.init_weight()

    def init_weight(self):
        for m in self.modules():	
            if isinstance(m, nn.Conv1d):	# Conv layer weights: normal distribution
                m.weight.data.normal_(0, 1)
            elif isinstance(m, nn.BatchNorm1d): 	
                m.weight.data.fill_(1)
                m.bias.data.zero_()

    def _calculate_fc_input_features(self, input_length):
        """Mock forward pass"""
        # 
        x = torch.randn(1, 4, input_length)
        #
        x = self.pool1(self.relu1(self.bn1(self.conv1(x))))
        x = self.pool2(self.relu2(self.bn2(self.conv2(x))))
        x = self.pool3(self.relu3(self.bn3(self.conv3(x))))

        self.fc_input_features = x.numel()  

    def forward(self, x):
        # x.shape  (batch_size, 4, input_length)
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
        x = x.view(batch_size, -1)

        # fully connected layer
        x = self.fc1(x)
        x = self.bn_ln1(x)
        x = self.relu4(x)
        x = self.dropout1(x)
        x = self.fc2(x)
        x = self.bn_ln2(x)
        x = self.relu5(x)
        x = self.dropout2(x)
        x = self.fc3(x)

        return x



if __name__ == "__main__":
    
    test_lengths = [301, 600, 1200, 2400]

    for length in test_lengths:
        print(f"\nTesting with input length: {length}")

        model = SimpleCNN(input_length=length)

        input_tensor = torch.randn(128, 4, length)
        
        output = model(input_tensor)

        print(f"Output shape: {output.shape}")
        print(f"FC input features: {model.fc_input_features}")