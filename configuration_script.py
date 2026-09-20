from pathlib import Path 
PROJECT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = PROJECT_DIR / 'results' 
FIGURES_DIR = RESULTS_DIR / 'figures' 
SRC_DIR = PROJECT_DIR / 'src' 
def make_directories(*args: Path): 
    """
    Tworzy niezbędne foldery
    """ 
    print("Utworzono foldery: ")
    for path in args:
        path.mkdir(exist_ok=True, parents=True) 
        print(f" {path}")

def main() -> None:
    make_directories(RESULTS_DIR, FIGURES_DIR, SRC_DIR)

if __name__=="__main__":
    main() 