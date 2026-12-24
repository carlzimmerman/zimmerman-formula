import LCC2_False
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. -/
namespace LCC2
example : F1 := u1
example : F2 := fun c lam kap rb rc phi y P hc => (u6 c lam kap rb rc phi y P hc).1
example : F3 := fun g M V hs hd hM => (u3 g M V hs hd hM).2
example : F4 := fun a b Phi y X h1 h2 h3 h4 => (u8b 0 a b Phi y X h1 h2 h3 h4).1
example : F5 := fun c lam kap Lam nu rb rc h y P hs hl hc => (u5 c lam kap rb rc h y P hs hl hc).1 Lam nu
example : U5 := u7
theorem hole : U4 := sorry
end LCC2
#print axioms LCC2.hole
