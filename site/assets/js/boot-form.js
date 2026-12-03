// Oracle site, Prepare: the form is shown once filled (style.css, .booting), after 1.5 s at most.
document.documentElement.classList.add('booting');
setTimeout(function () { document.documentElement.classList.remove('booting'); }, 1500);
