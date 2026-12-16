# BioPython Academy (installable web app)

A self-contained learning app with a beginner-to-advanced BioPython curriculum, code examples, knowledge checks, lesson search, saved progress, and offline caching after first load.

## Quick preview
Open `index.html` in a modern browser. Lesson navigation and progress work locally. Installability and offline caching require HTTPS (or localhost).

## Put it on your home screen (recommended)
1. Upload the contents of this folder to a static HTTPS host (for example, a GitHub Pages repository).
2. Open the published HTTPS address on your phone.
3. **Android / Chrome:** menu ⋮ → **Install app** or **Add to Home screen**.
4. **iPhone / Safari:** Share → **Add to Home Screen** → Add.
5. Open the new BioPython icon. After the first successful load, the app shell is cached for offline use.

The app cannot place an icon on your home screen automatically; the browser requires you to approve that action. Hosting is required for a genuine installable PWA. The ZIP includes the files needed for that.

## Publish with GitHub Pages
1. Create a GitHub repository and upload `index.html`, `manifest.webmanifest`, `sw.js`, and `icon.svg` (README optional).
2. In repository Settings → Pages, choose deploy from the main branch and root folder.
3. Wait for the HTTPS site URL, open it on your phone, and follow the home-screen steps above.

## Scope and scientific caution
The examples are teaching templates. Install Python and Biopython separately to run them. Replace placeholder filenames, accessions and contact email. Follow NCBI policies and validate all biological assumptions. The course is a guided foundation, not a certification or a substitute for the official documentation.

Official references:
- https://biopython.org/wiki/Documentation
- https://biopython.org/DIST/docs/tutorial/Tutorial.html
- https://docs.python.org/3/tutorial/
