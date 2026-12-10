# 13 · Markov chains and queues

Everything is in `lb.markov`.

**Use this for** n-step transition probabilities, state distributions after n steps, the Chapman–Kolmogorov equations, steady-state (stationary) distributions, classifying states, and M/M/1 queues.

## A Markov chain

```python
import lovebomb as lb
M = lb.markov

mc = M.MarkovChain("0 2/3 1/3; 1/2 0 1/2; 1/2 1/2 0", states=["A", "B", "C"])
mc
```

<!-- out -->
```text
MarkovChain(states=['A', 'B', 'C'])
⎡ 0   2/3  1/3⎤
⎢             ⎥
⎢1/2   0   1/2⎥
⎢             ⎥
⎣1/2  1/2   0 ⎦
```
<!-- /out -->

n-step transition matrix and the distribution after n steps:

```python
mc.n_step(2)
```

<!-- out -->
```text
Matrix([
[1/2,  1/6,  1/3],
[1/4, 7/12,  1/6],
[1/4,  1/3, 5/12]])
```
<!-- /out -->

```python
mc.distribution("1 0 0", 3)             # start in A; distribution after 3 steps
```

<!-- out -->
```text
[1/4, 1/2, 1/4]
```
<!-- /out -->

```python
mc.chapman_kolmogorov(2, 3).equal
```

<!-- out -->
```text
True
```
<!-- /out -->

## Steady state

```python
mc.steady_state()
```

<!-- out -->
```text
{'A': 1/3, 'B': 10/27, 'C': 8/27}
```
<!-- /out -->

## Classifying states

```python
mc.classify()
```

<!-- out -->
```text
table:
    class      type                period
    ─────────  ──────────────────  ──────
    {A, B, C}  recurrent (closed)       1
irreducible: True
aperiodic: True
ergodic: True
absorbing: []
```
<!-- /out -->

An absorbing chain (gambler's ruin with four states):

```python
ruin = M.MarkovChain("1 0 0 0; 1/2 0 1/2 0; 0 1/2 0 1/2; 0 0 0 1", states=["0", "1", "2", "3"])
ruin.classify()
```

<!-- out -->
```text
table:
    class   type                period
    ──────  ──────────────────  ──────
    {1, 2}  transient                2
    {0}     recurrent (closed)       1
    {3}     recurrent (closed)       1
irreducible: False
aperiodic: False
ergodic: False
absorbing: ['0', '3']
```
<!-- /out -->

A periodic chain:

```python
M.MarkovChain("0 1; 1 0").period(0)
```

<!-- out -->
```text
2
```
<!-- /out -->

```python
mc.plot()
```

<!-- out -->
![plot](images/13-Markov-and-queues-1.png)
<!-- /out -->

## M/M/1 queue

Customers arrive at 4 per hour; service takes 6 per hour:

```python
q = M.mm1(4, 6)
q
```

<!-- out -->
```text
rho: 0.666667  (= 2/3)
P0: 0.333333  (= 1/3)
Ls: 2
Lq: 1.33333  (= 4/3)
Ws: 0.5  (= 1/2)
Wq: 0.333333  (= 1/3)
Pn:
       n
    2/3 
    ────
     3  
P_at_least_k:
       k
    2/3 
P_wait_in_system_gt_t:
     -2⋅t
    ℯ    
P_wait_in_queue_gt_t:
       -2⋅t
    2⋅ℯ    
    ───────
       3   
units: L in customers, W in the time unit of the rates
```
<!-- /out -->

```python
q.Pn.subs("n", 3), q.P_wait_in_system_gt_t.subs("t", 1)
```

<!-- out -->
```text
(8/81, exp(-2))
```
<!-- /out -->
