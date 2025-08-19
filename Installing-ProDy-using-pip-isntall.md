## Here, we introduce the installation of _ProDy_ using pip install. There are a few steps listed below.

**Step 1.** First, you need to git clone the latest version of ProDy/prody main branch to a local directory. 
For example, you may want to create a folder called "Apps", install and manage all the software packages in this folder. From your terminal, you may type: 
<br /> mkdir Apps
<br />cd Apps 
<br />git clone https://github.com/prody/ProDy.git
<br />cd ProDy

**Step 2.** Make sure you have the pypi API key ready (or paste the pypi API key into your ~/.pypirc)

**Step 3.**. We suggest you to create a new conda environment, activate this new conda environment, such that _ProDy_ installation does not change/overwrite your other conda environment. After this, you may type: <br />
pip install build twine auditwheel patchelf

**Step 4.** Make sure you are in the ProDy directory from git clone. Type in the terminal: <br />
python -m build

**Step 5.** Run the command: <br />
auditwheel repair dist/*.whl

**Step 6.** Run the command: <br />
twine upload --repository pypi dist/*tar.gz wheelhouse/*

### Now, you should be ready to go. Enjoy! 