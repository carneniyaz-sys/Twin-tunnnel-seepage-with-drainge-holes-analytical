# Twin-tunnnel-seepage-with-drainge-holes-analytical
Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
School of Civil Engineering and Architecture, Zhejiang University.
All rights reserved.  
This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.

How to use these codes:
(a)	“Matlab_analytical” file
Single-tunnel model (Single_tunnel subfolder):
Please navigate the Current Folder in MATLAB to the directory matlab_coding/Single_tunnel. Subsequently, open and directly execute the main script Single_tunnel_main.m to complete the full analytical computations and post-processing visualizations.

Twin-tunnel model (Twin_tunnel subfolder):
Please navigate the Current Folder in MATLAB to the directory matlab_coding/Twin_tunnel. Open and directly execute the main script twin_tunnel_mains.m. The program will automatically invoke the Schwartz alternating iteration algorithm and output the final seepage field results.

(b) “Python_PINNS” file
To fully leverage the underlying computational power and hardware acceleration capabilities of the NVIDIA RTX 4060 Ti GPU, please ensure that the appropriate CUDA runtime environment and PyTorch (GPU version) dependencies are correctly configured in the operating system prior to execution.

Single-tunnel model (Single_tunnel subfolder):
Please open Windows PowerShell and sequentially enter the following commands to navigate to the corresponding directory and execute the model training and inference:

“# Navigate to the single-tunnel Python code directory
cd Python_coding\Single_tunnel

# Execute the main deep energy method program
python single_tunnel_dem.py”

Twin-tunnel model (Twin_tunnel subfolder):
Similarly, in Windows PowerShell, enter the following commands sequentially to execute the network training for the twin-tunnel coupled seepage model:
“# Navigate to the twin-tunnel Python code directory
cd Python_coding\Twin_tunnel

# Execute the main deep energy method program
python twin_tunnel_dem.py”

