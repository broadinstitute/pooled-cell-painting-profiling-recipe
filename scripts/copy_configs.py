import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils.io_utils import copy_configs_to_logs

if __name__ == "__main__":
    folder = copy_configs_to_logs(sys.argv[1], sys.argv[2])
    print(f"Copied configs to {folder}")
