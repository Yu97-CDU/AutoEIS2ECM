# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

from PyInstaller.utils.hooks import collect_data_files, collect_submodules

datas = collect_data_files('cvxopt')
hiddenimports = collect_submodules('cvxopt')
