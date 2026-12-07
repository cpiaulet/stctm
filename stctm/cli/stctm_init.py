# stctm/cli/stctm_init.py
def main(argv=None) -> int:
    """Set up the folders and configuration file of a new analysis (see stctm.initialize)."""
    from stctm.initialize import main as init_main
    return int(init_main(argv) or 0)
