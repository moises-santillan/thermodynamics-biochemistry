# Computational exercises: reference solutions

Each chapter of the book ends with a set of computational exercises. They are stated without code, so students can use any language. Those marked **[S]** have reference solutions in `solutions.py`, one function per exercise:

```
python solutions.py                     # all solutions, quick versions (about a minute)
python solutions.py --full              # larger samples
python solutions.py ch17_kramers        # one solution
```

Requirements: Python 3.10+, numpy and scipy.

The solutions are written for clarity, not speed. Each function prints the quantity the exercise asks for and the theoretical value it should be compared with, for example a Kramers rate or a Jarzynski estimate. Instructors may prefer to keep this folder out of the public repository.
