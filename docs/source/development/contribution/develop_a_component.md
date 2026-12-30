(landlab-component-dev-page)=

# Develop your own component or utility

Landlab grows and improves thanks to user contributions. We encourage you to
develop your own component or utility!

Thank you to all who have contributed to landlab!

In addition to components, Landlab has many utilities useful in creating
components and doing model output post-processing. While this document
primarily discusses creating, documenting, and testing a components, most of
the steps are the same for developing a utility. Unlike a component, a utility
can just be a function. But like a component, we expect contributed utilities
to follow the landlab standard practices outlined in our documentation.

Once you have installed Landlab ({ref}`developer install <install>`)
and {ref}`created your own branch <landlab-develop-with-git>`, you can start
writing a Python script for your component.

See [this tutorial](https://mybinder.org/v2/gh/landlab/landlab/master?filepath=docs/source/tutorials/making_components/making_components.ipynb)
for instructions on the structure and content of your component code. See also
[this example pull request](https://github.com/landlab/landlab/pull/678), which
shows you the common set of files (such as `__init__.py` and documentation
files) that get added or modified when a component is added to Landlab.

See the {ref}`Standard Naming conventions <component-standard-names>` for good practice
on parameters and variables naming.

The following pages describe the software development practices that Landlab
strives to follow. Our goal is to make the capabilities of Landlab
well-documented to support new users while not enforcing substantial burdens on
community contributors. If you have any questions about the process after you
have finished reading the documentation, consider making an
[Issue](https://github.com/landlab/landlab/issues/) to ask the
development team for help.

We recommend that you review the Landlab [development practices](/development/practices/index).

## Files structure

From the root of the Landlab repository, create a folder under
`src/landlab/components` called `<my_component_name>` that contains:

- Your Python script `my_component_name.py`

- `__init__.py` which is structured as

  ```python
  from .my_component_name import MyComponent

  __all__ = [
      "MyComponent",
  ]
  ```

  Here, `my_component_name` is the name of the Python module and `MyComponent`
  is the class defined in that module.

  Define complete component metadata in the class's `_info` attribute, as
  described in the {ref}`component recommendations <dev-component-rules>`.
  The `docs/index.toml` file is generated from component metadata with
  `nox -s build-index`; do not edit it manually.

  See [this tutorial](https://mybinder.org/v2/gh/landlab/landlab/master?filepath=docs/source/tutorials/making_components/making_components.ipynb)
  on making a component for additional document requirements.

  In addition there are a number of recommendations and requirements for
  Landlab components {ref}`summarized here <dev-component-rules>`.

- a folder in `tests/components/<my_component_name>` containing
  unit tests. The unit tests are run every time changes are pushed to the
  Landlab repository. They should go through every line of your code (e.g.
  test every possible scenario in if/else loops, exceptions, etc.). See
  [the tutorial on making a component](https://mybinder.org/v2/gh/landlab/landlab/master?filepath=docs/source/tutorials/making_components/making_components.ipynb)
  for instructions about making docstring tests and the next section for more
  information about making the unit tests.

- descriptive docstrings for the component and its public methods. The API
  reference is generated from the Python source when the documentation is built.

Once everything is working, you can {ref}`create a pull request <landlab-develop-with-git>`
to have your branch merged into the master so that your component can be
included in the Landlab library and used by others.

This will trigger {ref}`continuous integration testing <dev-ci>` of your branch
(doc tests, unit tests, and lint) to ensure its compatibility on all supported
environments. You can find the results of these tests on the GitHub page of
your pull request. If the tests fail, edit your files and commit your changes
to re-run the tests (you don't need to make another pull request).

## Getting your component into the documentation

Landlab uses Sphinx to generate the {ref}`API reference <api>` from component
source code and docstrings. The user-guide component list is generated from
`docs/index.toml`, which is built from each component's metadata with
`nox -s build-index`. You do not need to create or edit individual component
reference pages or a manual component toctree.

Note your component won't appear on the user-facing part of the website until
it's included in a Landlab release.

## Your component is accepted to Landlab. What's next?

Congrats on all your hard work! Once you know your component has been accepted
and is included in a Landlab release, please
[add it to the CSDMS Model Repository](https://csdms.colorado.edu/wiki/Contribute_model).
You can link directly to the source code on Github. Just fill out the questionnaire.

Have you written up some tutorials or Jupyter notebooks to help teach new users
about your component? Consider submitting a tutorial along with your component.

If you've presented a poster or submitted a paper about your Landlab component,
advertise your work on the {ref}`Landlab Papers and Presentations <papers>`
page. Make your request to a member of the Landlab development team via a
GitHub Issue. If you'd like, also attach an abstract or poster PDF.

## I'm still confused

The Landlab development team will be happy to hear from you.
[Create an issue](https://github.com/landlab/landlab/issues) and we'll try to
resolve your problem.
