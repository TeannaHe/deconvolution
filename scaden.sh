#pip install scaden

### 123的pip坏了，针对用户级（不动系统）的操作
#wget https://bootstrap.pypa.io/get-pip.py -O get-pip.py
#python get-pip.py --user
#~/.local/bin/pip --version
#~/.local/bin/pip install scaden --user

## test data #########################################################################################
#cd /mpathd/users/jiaying/Project/deconvolution
#mkdir scaden-example_data
#cd scaden-example_data
### generate the example data:
#scaden example --out ./
## example_bulk_data.txt
## example_celltypes.txt
## example_counts.txt
### generate training data
#scaden simulate --data / -n 100 --pattern "*_counts.txt"
### perform the preprocessing using the training data and the bulk data file
#scaden process ./data.h5ad ./example_bulk_data.txt
### Now you can perform training. The following command performs training for 5000 steps per model and saves the trained weights to the "model" directory, which will be created
#scaden train processed.h5ad --steps 5000 --model_dir model
### use the trained model to perform prediction
#scaden predict --model_dir model ./example_bulk_data.txt

dataset=$1
dataPath=/mpathd/users/jiaying/Project/deconvolution/Deconvolution-seuratObj-from-Wing/scaden/ref${dataset}

cd $dataPath
time scaden simulate --data ./ -n 100 --pattern "*_counts_for_deconvolution.txt" #在这里，程序自己调用了ref1_celltypes.txt
#INFO     Datasets: ['ref1']                             bulk_simulator.py:84
#INFO     Simulating data from ref1                      bulk_simulator.py:89
#INFO     Loading ref1 dataset ...                      bulk_simulator.py:141
#INFO     Merging unknown cell types: ['unknown']                                                     bulk_simulator.py:107
#INFO     Subsampling ref1 ...                                                                        bulk_simulator.py:110
#Normal samples 50 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#Sparse samples 50 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#/data120/home/users/jiaying/.local/lib/python3.8/site-packages/anndata/_core/anndata.py:121: ImplicitModificationWarning: Transforming to str index.
#  warnings.warn("Transforming to str index.", ImplicitModificationWarning)
#  ... storing 'ds' as categorical
#  INFO     Finished data simulation!                                                                    bulk_simulator.py:92
#  INFO     Merging datasets: ['./ref1.h5ad'] into data.h5ad                                            bulk_simulator.py:327
#
#real    13m34.537s
#user    12m54.395s
#sys     0m26.813s
time scaden process ./data.h5ad ./RSEM.geneMerged
#INFO     Found 16463 common genes.                                                                         functions.py:88
#INFO     Pre-processing raw data ...                                                                       functions.py:58
#INFO     Subsetting genes ...                                                                              functions.py:61
#INFO     Scaling using log_min_max                                                                         functions.py:65
#INFO     Writing to disk ...                                                                               functions.py:69
#INFO     Data pre-processing done.                                                                         functions.py:71
#INFO     Created processed file: processed.h5ad                                                            functions.py:72
#
#real    0m7.937s
#user    0m9.468s
#sys     0m6.701s
time scaden train processed.h5ad --steps 5000 --model_dir model
#INFO     Training M256 Model ...										train.py:54
#2025-10-22 16:16:53.228100: E tensorflow/compiler/xla/stream_executor/cuda/cuda_driver.cc:268] failed call to cuInit: CUDA_ERROR_NO_DEVICE: no CUDA-capable device is detected
#M256 Step: 720, Loss: 0.0002 ━━━━━━━━━━━━━━╸━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#M256 Step: 724, Loss: 0.0003 ━━━━━━━━━━━━━━╸━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#M256 Step: 4999, Loss: 0.0000 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#WARNING:tensorflow:Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics`will be empty until you train or evaluate the model.
#WARNING  Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics` will saving_utils.py:359
#         be empty until you train or evaluate the model.
#INFO:tensorflow:Assets written to: model/m256/assets
#INFO     Assets written to: model/m256/assets                                                                   builder_impl.py:804INFO     Training M512 Model ...                                                                                         train.py:69m512 Step: 4999, Loss: 0.0008 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━WARNING:tensorflow:Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics` will be empty until you train or evaluate the model.
#	 WARNING  Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics` will  saving_utils.py:359
#	 be empty until you train or evaluate the model.
#INFO:tensorflow:Assets written to: model/m512/assets
#INFO     Assets written to: model/m512/assets                                                                   builder_impl.py:804
#INFO     Training M1024 Model ...                                                                                        train.py:8
#M1024 Step: 4999, Loss: 0.0007 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
#WARNING:tensorflow:Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics` will be empty until you train or evaluate the model.
#WARNING  Compiled the loaded model, but the compiled metrics have yet to be built. `model.compile_metrics` will saving_utils.py:359
#Be empty until you train or evaluate the model.
#INFO:tensorflow:Assets written to: model/m1024/assets
#INFO     Assets written to: model/m1024/assets                                                                  builder_impl.py:804
#INFO     Training finished.                                                                                            train.py:98
#
#Real    26m40.690s
#User    239m33.343s
#Sys     343m31.328s

time scaden predict --model_dir model ./RSEM.geneMerged
#INFO     Loaded pre-trained model: m256                                                                      scaden.py:280
#16/16 [==============================] - 0s 5ms/step
#INFO     Loaded pre-trained model: m512                                                                      scaden.py:280
#16/16 [==============================] - 0s 6ms/step
#INFO     Loaded pre-trained model: m1024                                                                     scaden.py:280
#16/16 [==============================] - 0s 8ms/step
#INFO     Created cell composition predictions: scaden_predictions.txt                                        predict.py:81
#
#real    0m13.164s
#user    0m17.618s
#sys     0m10.022s

