"""Sign in or create an account; a ready-made demo account is one click away."""

import streamlit as st

from affinitylens.ui import auth, helix_skin, theme

theme.apply()
helix_skin.apply()
auth.ensure_demo()
helix_skin.hero(
    "Sign in to", "start screening", "Use your account, create one, or try the demo.", "Account"
)


def _enter(name: str, email: str) -> None:
    st.session_state["user"] = {"name": name, "email": email}
    st.switch_page("views/workspace.py")


tab_in, tab_up = st.tabs(["Sign in", "Create account"])
with tab_in, st.form("signin"):
    email = st.text_input("E-mail")
    pw = st.text_input("Password", type="password")
    if st.form_submit_button("Sign in", type="primary"):
        name = auth.sign_in(email, pw)
        if name is None:
            st.error("E-mail or password is not right.")
        else:
            _enter(name, email.strip().lower())
with tab_up, st.form("signup"):
    n = st.text_input("Your name")
    e = st.text_input("E-mail", key="su_email")
    p = st.text_input("Password (8 or more characters)", type="password", key="su_pw")
    if st.form_submit_button("Create account", type="primary"):
        try:
            _enter(auth.sign_up(e, n, p), e.strip().lower())
        except ValueError as exc:
            st.error(str(exc))

st.markdown(
    f'<div class="hx-card"><b>Demo account</b><br>E-mail {auth.DEMO_EMAIL}, password '
    f"{auth.DEMO_PASSWORD}. It is shared and local to this app.</div>",
    unsafe_allow_html=True,
)
if st.button("Continue with the demo account"):
    _enter(auth.DEMO_NAME, auth.DEMO_EMAIL)
