# Source and check record

The only problem source consulted was the supplied text of PC-90785, issue #5801, on the largest Lyapunov exponent of a dilute hard-disk gas. The complete local input was read, SHA-256 `c6c3519d41d89f431637b2ff2d3606f04686772823850c289dea0e4e24ee28d3`. No external URL, PDF, repository or live issue page was opened. No result from the bibliography of the problem is invoked. The geometric bound, equilibrium estimates and limiting argument used here are given in the proof.

The finite checks use Python 3.13.18, standard library only, isolated execution, bytecode writing disabled and warnings treated as errors. Ordinary and optimized execution are compared to the recorded output; an extra argument must give exit status 2. The rational examples compare the common-time differential against a contact-time shift calculation, then check the matrix product, symplectic identity, rank-one volume jump and gap estimate. These local matrices are not claimed to form a physical orbit. The contact-word check tests reordering by residual-component size for all five-contact words on four labels and two cutoffs. These checks cannot establish the measure-theoretic or asymptotic claims.

SHA-256 for the proof and check materials:

- `PROOF.md`: `2de8f5db54d288c4303025f8bf801d737aadd0a0c1fbb8b711f629894ed0b828`
- `README.md`: `358802683757882c137196d20267b288380466bb16320dd72f37db6968d74c77`
- `verify.py`: `caaf635344c5b55b287dc8ae92a67ae712abe6043511591b7206c9a37c60ea6d`
- `check_output.txt`: `0c474b10f990476bfe142edf39844effc0462524280cdc566967bb6b1b6c8c0d`
