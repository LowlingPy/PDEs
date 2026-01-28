from src.dalembert import make_dalembert_animation

if __name__ == "__main__":
    path = make_dalembert_animation(filename="dalembert_gaussian.gif")
    print("Saved:", path)
